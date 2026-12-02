// SPDX-FileCopyrightText: 2026 <Oliver A. Bramley; Technical University of Denmark>
//
// SPDX-License-Identifier: AGPL-3.0-only

//! Plot consolidated Monte Carlo Parquet results and configured thermal histories.
//!
//! [`crate::parquet_read::read_fill_points`] loads fill-statistic curves and
//! [`crate::parquet_read::read_event_series`] loads filtered event counts.
//! [`crate::plotting::build_default_plots`] renders the standard SVG set using unit-aware axes,
//! line series, and uncertainty bands.

use plotters::prelude::*;
use plotters::coord::CoordTranslate;
use std::{ ops::Range, path::PathBuf};

use crate::errors::PlotError;
use crate::filesystem::FileSystemControl;
use crate::inputs::ResolvedExperiment;
use crate::parquet_read::{EventFilters, EventSelection, read_fill_points,read_event_series};

use common::units::Dimension;
use common::numeric::Float;
use common::{quantities::Quantity, units::Unit};

/// Expand a finite data extent so Plotters always receives a non-empty range.
fn padded_range(val1: Float, val2: Float) -> Result<Vec<Float>, PlotError> {

    let span = val1 - val2;

    let padding = if span.abs() > 0.0 {
        span * 0.005
    } else {
        val1*0.0005
    };
    if val1 > val2 {
        Ok(vec![val1+padding, val2-padding])
   
    } else {
        Ok(vec![val1-padding, val2+padding])
    }
}


#[derive(Clone)]
/// Axis label, unit-bearing padded endpoints, and numeric plotting range.
pub struct PlotAxis {
    /// Base axis label, before any unit suffix.
    pub label: String,
    /// Whether the constructor inferred the label from the quantity dimension.
    pub default_label: bool,
    /// Padded axis endpoints and their unit, rather than the complete input series.
    pub quantity: Quantity<Vec<Float>>, 
    /// Numeric plotting interval in the stored axis unit.
    pub range: Range<Float>,
}
impl PlotAxis {
    /// Create an axis from the first and last quantity values, adding range padding.
    ///
    /// Time and temperature receive default labels; other dimensions require one.
    /// Panics if the quantity has no values.
    fn new(quantity: &Quantity<Vec<Float>>, label: Option<String>, norm_ordering: bool) -> Result<Self, PlotError>{
        
        let (label, default_label) = match label{
            Some(label) => (label, false),
            None => {
                match quantity.unit.dimension {
                    Dimension::Temperature { .. } => (format!("Temperature"), true),
                    Dimension::Time { .. } => (format!("Time"), true),
                    _ => {
                        return Err(PlotError::Setup {
                            source: "axis label not specified".into(),
                            message: "Only Time and Temperature axis labels cannot be left unspecified".into(),
                        });
                    }
                }
            }
        };
        
        let padded_range = padded_range(
            *quantity.value.first().expect("value is empty"),
            *quantity.value.last().expect("value is empty")
        )?;
        let padded_range = if norm_ordering{
            padded_range
        } else{
            vec![padded_range[1],padded_range[0]]
        };
        let quantity = Quantity { value: padded_range, unit: quantity.unit.clone(), distribute: false, function: None };
        let range = quantity.value[0]..quantity.value[1];
        return Ok( Self { label, default_label, quantity, range })

    }


    /// Convert stored axis endpoints to a compatible unit and refresh the numeric range.
    fn convert_axis_unit(
        &mut self, new_unit: &Unit
    )  -> Result<(), PlotError> {

        self.quantity.change_unit(new_unit.clone())
            .map_err(|message| PlotError::Setup {
                source: "axis conversion".into(),
                message,
            })?;
        self.range = self.quantity.value[0]..self.quantity.value[1];
        Ok(())
    }

    /// Replace the axis base label while retaining its unit and default-label flag.
    fn update_label(&mut self, new_name: &str) {
        self.label = new_name.into()
    }

    /// Format the base label with its unit, omitting units for dimensionless axes.
    fn get_label(&self) -> String{

        match self.quantity.unit.dimension {
            Dimension::Dimensionless =>  format!("{}",self.label), 
            _ => format!("{} ({})", self.label, self.quantity.unit)
        }

    }
}

#[derive(Clone)]
/// Unit-bearing x/y coordinates and styling for a plotted line.
pub struct Line {
    /// Legend text for this line.
    pub label: String,
    /// Whether to include this line in the legend.
    pub plot_label: bool,
    /// Horizontal coordinate values and their unit.
    pub x: Quantity<Vec<Float>>,
    /// Vertical coordinate values and their unit.
    pub y: Quantity<Vec<Float>>,
    /// RGB stroke colour.
    pub colour: RGBColor,
    /// Stroke opacity passed to Plotters.
    pub opacity: f64
}
impl Line {

    /// Clone coordinate quantities into a black line with the supplied opacity.
    ///
    /// A supplied label enables its legend entry. Coordinate lengths and units
    /// are checked when the line is added to a plot.
    pub fn new(x: &Quantity<Vec<Float>>, y: &Quantity<Vec<Float>>, opacity: f64, label: Option<String>,) -> Result<Self, PlotError> {
        
        let (label, plot_label) = match label{
            Some(label) => (label, true),
            None => ("".into(),false)
        }; 
        Ok(Self { label, plot_label, x: x.clone(), y: y.clone(), colour: RGBColor(0, 0, 0), opacity }) 

    }

    /// Require axis-compatible dimensions and equal coordinate lengths of at least two.
    fn line_check(&self, 
        x_axis: &PlotAxis, 
        y_axis: &PlotAxis,
    ) -> Result<(), PlotError> {
        
        if !self.x.unit.dimension.same_kind(&x_axis.quantity.unit.dimension) {
            return Err(PlotError::Setup {
                source: "x-axis unit".into(),
                message: format!("{} cannot be plotted on {}", self.x.unit, x_axis.quantity.unit),
            })
        }
        if !self.y.unit.dimension.same_kind(&y_axis.quantity.unit.dimension) {
            return Err(PlotError::Setup {
                source: "y-axis unit".into(),
                message: format!("{} cannot be plotted on {}", self.y.unit, y_axis.quantity.unit),
            })
        }
        if self.x.value.len() != self.y.value.len() || self.x.value.len() < 2 {
            return Err(PlotError::Setup {
                source: "line coordinates".into(),
                message: "x and y must have equal lengths and at least two points".into(),
            })
        }
        Ok(())
    }
    /// Pair borrowed x/y coordinates, truncating to the shorter vector if lengths differ.
    pub fn get_plot_values(&self) -> Vec<(&f64, &f64)> {
        self.x.value.iter().zip(self.y.value.iter()).collect()
    }
    /// Replace the line colour.
    pub fn update_colour(&mut self, new_col: RGBColor) {
        self.colour = new_col;
    }
    /// Replace the line label and enable its legend entry.
    pub fn update_label(&mut self, new_name: &str) {
        self.label = new_name.into();
        self.plot_label = true
    }
    /// Enable or hide the line legend entry without changing its text.
    pub fn toggle_label(&mut self, show: bool) {
        self.plot_label = show;
    }
    /// Store the line opacity without clamping; Plotters interprets it during rendering.
    pub fn update_opacity(&mut self, opacity: f64) {
        self.opacity = opacity;
    }

    /// Convert coordinates for each supplied target unit and reject non-finite results.
    ///
    /// An omitted target retains that coordinate unit. Changes made before a
    /// later conversion error are retained.
    fn convert_units(
        &mut self, 
        x_unit: &Option<Unit>, 
        y_unit: &Option<Unit>,
    )  -> Result<(), PlotError> {

        if let Some(new_unit) = x_unit{
            self.x.change_unit(new_unit.clone())
            .map_err(|message| PlotError::Setup {
                source: "line x unit conversion".into(),
                message,
            })?;

        }
        if let Some(new_unit) = y_unit{
            self.y.change_unit(new_unit.clone())
            .map_err(|message| PlotError::Setup {
                source: "line y unit conversion".into(),
                message,
            })?;
        }

        if self.x.value.iter().chain(&self.y.value).any(|value| !value.is_finite()) {
            return Err(PlotError::Setup {
                source: "line coordinates".into(),
                message: "coordinates must all be finite".into(),
            });
        }
        Ok(())
    }


}

/// Filled region between two unit-bearing lines, with optional legend text.
pub struct ShadedBand {
    /// Legend text for the filled band.
    pub label: String,
    /// Whether to include the band in the legend.
    pub plot_label: bool,
    /// Upper boundary coordinates and styling.
    pub upper: Line,
    /// Lower boundary coordinates and styling.
    pub lower: Line, 
    /// RGB fill colour.
    pub colour: RGBColor,
    /// Fill opacity passed to Plotters.
    pub opacity: f64,
}

impl ShadedBand {
    /// Build a black shaded band from cloned lower and upper boundary coordinates.
    ///
    /// A supplied label enables its legend entry. Boundary compatibility is
    /// checked when the band is added to a plot.
    fn new(
        lower_x: &Quantity<Vec<Float>>, 
        lower_y: &Quantity<Vec<Float>>, 
        upper_x: &Quantity<Vec<Float>>, 
        upper_y: &Quantity<Vec<Float>>, 
        opacity: f64, label: Option<String>,
    ) -> Result<Self, PlotError> {
        
        let upper = Line::new(upper_x, upper_y, opacity, None)?;
        let lower = Line::new(lower_x, lower_y, opacity, None)?;
        let (label, plot_label) = match label{
            Some(label) => (label, true),
            None => ("".into(),false)
        }; 

        Ok(Self {label, plot_label, upper, lower, colour: RGBColor(0, 0, 0), opacity }) 

    }
    /// Trace the lower boundary forward and the upper boundary backward to form a polygon.
    fn get_plot_values(&self) -> Vec<(f64, f64)>{
        let mut points: Vec<_> = self.lower.x.value.iter()
        .copied()
        .zip(self.lower.y.value.iter().copied())
        .collect();

    points.extend(
        self.upper.x.value.iter()
            .copied()
            .zip(self.upper.y.value.iter().copied())
            .rev(),
    );

    points
  
    }
    /// Validate both boundaries against the axes and require identical x coordinates.
    fn band_check(
        &self,
        x_axis: &PlotAxis, 
        y_axis: &PlotAxis,
    )-> Result<(), PlotError> {
        self.upper.line_check(x_axis, y_axis)?;
        self.lower.line_check(x_axis, y_axis)?;
        if self.lower.x.value.len() != self.upper.x.value.len()
            || self.lower.x.value.iter().zip(&self.upper.x.value).any(|(a, b)| a != b)
        {
            return Err(PlotError::Setup {
                source: "shaded band".into(),
                message: "the two band boundaries must use matching x coordinates".into(),
            });
        }
        Ok(())

    }

    /// Replace the band colour and the colours of both boundary lines.
    fn update_colour(&mut self, new_col: RGBColor) {
        self.upper.update_colour(new_col);
        self.lower.update_colour(new_col);
        self.colour = new_col;
    }

    /// Store the band opacity and apply it to both boundary lines.
    fn update_opacity(&mut self, opacity: f64) {
        self.upper.update_opacity(opacity);
        self.lower.update_opacity(opacity);
        self.opacity = opacity;
    }
    /// Replace the band label and enable its legend entry.
    fn update_label(&mut self, new_name: &str) {
        self.label = new_name.into();
        self.plot_label = true
    }
    /// Enable or hide the band legend entry without changing its text.
    fn toggle_label(&mut self, show: bool) {
        self.plot_label = show;
    }

}

/// SVG destination, dimensions, axes, series, shaded bands, and legend setting.
pub struct Plot {
    /// Destination SVG file path.
    pub output: PathBuf, 
    /// SVG drawing width in pixels.
    pub width: u32, 
    /// SVG drawing height in pixels.
    pub height: u32,
    /// Horizontal axis bounds, unit, and label.
    pub x_axis: PlotAxis,
    /// Vertical axis bounds, unit, and label.
    pub y_axis: PlotAxis,
    /// Line series rendered in the plot.
    pub lines: Vec<Line>,
    /// Optional filled uncertainty regions.
    pub bands: Option<Vec<ShadedBand>>,
    /// Whether to draw the configured series legend.
    pub key: bool

}

impl Plot {

    /// Construct axes, validate line and band compatibility, and convert coordinates to axis units.
    ///
    /// Axis quantities supply their endpoints and must be nonempty. Time and
    /// temperature labels may be inferred; other dimensions need explicit labels.
    /// The SVG is written only when [`Self::generate_plot`] is called.
    pub fn new(
        output: PathBuf, 
        width: u32, 
        height: u32, 
        x_axis: &Quantity<Vec<Float>>, 
        x_axis_label: Option<String>,
        y_axis: &Quantity<Vec<Float>>, 
        y_axis_label: Option<String>,
        x_order: bool,
        y_order: bool,
        lines: Vec<Line>,
        bands: Option<Vec<ShadedBand>>,
        key: bool,
    
    ) -> Result<Self, PlotError> {

        let x_axis = PlotAxis::new(x_axis, x_axis_label, x_order)?;
        let y_axis = PlotAxis::new(y_axis, y_axis_label, y_order)?;
        Plot::check_axis_quantity_compatibility(&x_axis, &y_axis, &lines, &bands)?;

        let mut plot = Self{
            output: output,
            width: width,
            height: height,
            x_axis: x_axis,
            y_axis: y_axis,
            lines: lines,
            bands: bands,
            key
        };
        plot.convert_coordinates(
            &Some(plot.x_axis.quantity.unit.clone()),
            &Some(plot.y_axis.quantity.unit.clone()))?;

        Ok(plot)

    }

    /// Validate every line and shaded boundary against the chosen axes.
    fn check_axis_quantity_compatibility(
        x_axis: &PlotAxis, 
        y_axis: &PlotAxis, 
        lines: &[Line], 
        bands: &Option<Vec<ShadedBand>>
    ) -> Result<(), PlotError> {
            
        for l in lines {
            l.line_check(x_axis, y_axis)?;
        }
        if let Some(bands) = bands {
            for b in bands {
                b.band_check(x_axis, y_axis)?;
            }
        }
        Ok(())
    }

    /// Convert either axis to its supplied target unit, leaving omitted axes unchanged.
    fn convert_axis(
        &mut self, 
        x_unit: &Option<Unit>, 
        y_unit: &Option<Unit>
    ) -> Result<(), PlotError> {

        if let Some(new_unit) = x_unit{
            self.x_axis.convert_axis_unit(new_unit)?;
        }

        if let Some(new_unit) = y_unit{
            self.y_axis.convert_axis_unit(new_unit)?;
        }

        Ok(())
    }

    /// Convert every line and band boundary to the supplied x/y target units.
    fn convert_coordinates(
        &mut self, 
        x_unit: &Option<Unit>, 
        y_unit: &Option<Unit>
    ) -> Result<(), PlotError> {
       
        for l in self.lines.iter_mut() {
            l.convert_units(x_unit, y_unit)?;
        }
        if let Some(bands) = &mut self.bands {
            for b in bands {
                b.upper.convert_units(x_unit, y_unit)?;
                b.lower.convert_units(x_unit, y_unit)?;
            }
        }
        Ok(())
   
    }

    /// Render the configured axes, series, bands, and optional legend to an SVG file.
    ///
    /// The destination parent directory must exist. Backend drawing and file
    /// output errors are reported with the output path.
    pub fn generate_plot(
        &self
    ) -> Result<(), PlotError> {

        let root = SVGBackend::new(
            &self.output, 
            (self.width, self.height)
        )
        .into_drawing_area();

        root.fill(&WHITE).map_err(|error| PlotError::Draw {
            path: self.output.clone(),
            message: format!("{error:?}"),
        })?;

        let mut chart = ChartBuilder::on(&root)
            .margin(40)
            .x_label_area_size(110)
            .y_label_area_size(170)
            .build_cartesian_2d(
                self.x_axis.range.clone(),
                self.y_axis.range.clone(),)
            .map_err(|error| PlotError::Draw {
                    path: self.output.clone(),
                    message: format!("{error:?}"),
        })?;

        chart
            .configure_mesh()
            .label_style(("sans-serif", 28))
            .axis_desc_style(("sans-serif", 36))
            .x_desc(self.x_axis.get_label())
            .y_desc(self.y_axis.get_label())
            .draw()
            .map_err(|error| PlotError::Draw {
                path: self.output.clone(),
                message: format!("{error:?}"),
        })?;

        for line in &self.lines {
            let mut points: Vec<_> = line.x.value.iter()
                .zip(&line.y.value)
                .map(|(&x, &y)| (x, y))
                .collect();

            // Remove consecutive points drawn at the same position.
            points.dedup_by_key(|point| chart.as_coord_spec().translate(point));

            let drawn = chart.draw_series(LineSeries::new(
                points,
                line.colour.mix(line.opacity).stroke_width(4),
            ))
            .map_err(|error| PlotError::Draw {
                path: self.output.clone(),
                message: format!("{error:?}"),
            })?;
            if line.plot_label {
                drawn
                .label(line.label.clone())
                .legend(move |(x, y)| {
                    PathElement::new(
                        [(x, y), (x + 20, y)],
                        line.colour.mix(line.opacity).stroke_width(2),
                    )
                });
            }
        }

        if let Some(bands) = &self.bands {
            for band in bands {
                let n = band.lower.x.value.len();
                let mut points = Vec::with_capacity(2 * n);
                points.extend(
                    band.lower.x.value.iter()
                        .zip(&band.lower.y.value)
                        .map(|(&x, &y)| (x, y)),
                );
                points.dedup_by_key(|point| chart.as_coord_spec().translate(point));
                points.extend(
                    band.upper.x.value.iter()
                        .zip(&band.upper.y.value)
                        .rev()
                        .map(|(&x, &y)| (x, y)),
                );
                points.dedup_by_key(|point| chart.as_coord_spec().translate(point));
                let drawn = chart.draw_series(std::iter::once(Polygon::new(
                    points,
                    band.colour.mix(band.opacity).filled(),
                )))
                .map_err(|error| PlotError::Draw {
                    path: self.output.clone(),
                    message: format!("{error:?}"),
                })?;
                if band.plot_label {
                    drawn
                    .label(band.label.clone())
                    .legend(move |(x, y)| {
                        Rectangle::new(
                            [(x, y - 5), (x + 20, y + 5)],
                            band.colour.mix(band.opacity).filled(),
                        )
                    });
                }
            }
        }
        if self.key{
            chart
                .configure_series_labels()
                .label_font(("sans-serif", 28))
                .position(SeriesLabelPosition::UpperRight)
                .background_style(WHITE.mix(0.8))
                .border_style(BLACK)
                .draw()
                .map_err(|error| PlotError::Draw {
                    path: self.output.clone(),
                    message: format!("{error:?}"),
                })?;
        }

        root.present().map_err(|error| PlotError::Draw {
            path: self.output.clone(),
            message: format!("{error:?}"),
        })?;

        Ok(())
    }

}
/// Coordinate or fill-statistic column selectable for a continuous plot.
pub enum PlotTypes{
    /// Profile time coordinate.
    Time,
    /// Profile temperature coordinate.
    Temp,
    /// Arithmetic mean filling fraction.
    Mean,
    /// Median filling fraction.
    Median,
    /// Population standard deviation of filling fractions.
    PopSD,
    /// Sample standard deviation of filling fractions.
    SampleSD,
    /// 10th percentile of filling fractions.
    Q010,
    /// 25th percentile of filling fractions.
    Q025,
    /// 75th percentile of filling fractions.
    Q075,
    /// 90th percentile of filling fractions.
    Q090,
}

impl PlotTypes{
    /// Return the corresponding column name in the fill-statistics Parquet schema.
    fn get_str(&self) -> &str {
        match self {
            PlotTypes::Temp => "temperature",
            PlotTypes::Time => "time",
            PlotTypes::Mean => "mean",
            PlotTypes::Median => "median",
            PlotTypes::PopSD => "pop_standard_deviation",
            PlotTypes::SampleSD =>  "sample_standard_deviation",
            PlotTypes::Q010 =>  "quantile_0_1",
            PlotTypes::Q025 =>  "quantile_0_25",
            PlotTypes::Q075 =>  "quantile_0_75",
            PlotTypes::Q090 =>  "quantile_0_9",
        }
    }
}
/// Uncertainty band to display with a continuous filling curve.
pub enum  RangeType{ 
    /// Mean plus or minus the population standard deviation.
    PopSD,
    /// Mean plus or minus the sample standard deviation.
    SampleSD,
    /// Central 80 percent interval, from the 10th to the 90th percentile.
    M80,
    /// Central 50 percent interval, from the 25th to the 75th percentile.
    M50,
    /// Draw the curve without a shaded uncertainty band.
    None,
}
impl RangeType {
    /// Return the legend label for the selected uncertainty range.
    fn get_str(&self) -> &str {
        match self {
            RangeType::PopSD => "Mean ± standard deviation",
            RangeType::SampleSD =>  "Mean ± standard deviation",
            RangeType::M80 =>  "10th–90th percentile",
            RangeType::M50 =>  "25th–75th percentile",
            RangeType::None =>  "",
        }
    }
    /// Return the range suffix for a plot filename, or none when no band is selected.
    fn get_file_name(&self) -> Option<&str> {
         match self {
            RangeType::PopSD => Some("pop_sd"),
            RangeType::SampleSD =>  Some("sample_sd"),
            RangeType::M80 =>  Some("middle_80_p"),
            RangeType::M50 =>  Some("middle_50_p"),
            RangeType::None =>  None,
        }

    }
}

/// Load a fill-statistics curve and optional uncertainty band, then write its SVG.
///
/// Only time and temperature x axes are supported. Data are read at the
/// full repetition checkpoint and converted to the configured axis units.
fn continuous_plot(
    filesystem_control: &FileSystemControl, 
    x_type: PlotTypes,
    y_type: PlotTypes,
    band_type: RangeType,
    inputs: &ResolvedExperiment, 
    exp_num: usize) -> Result<(), PlotError> {

        let (x, y) = read_fill_points(
            filesystem_control.get_average_fill_file(exp_num), 
            x_type.get_str(), 
            y_type.get_str(), 
            None,
        )?;
        let band = match band_type {
            RangeType::None => None,
            RangeType::PopSD => {
                let (x_sd, y_sd)  = read_fill_points(
                    filesystem_control.get_average_fill_file(exp_num), 
                    x_type.get_str(), 
                    PlotTypes::PopSD.get_str(), 
                    None,
                )?;
                let upper: Vec<f64> =  y.value.iter()
                    .zip(&y_sd.value)
                    .map(|(&x, &y)| x + y)
                    .collect();
                let lower: Vec<f64> =  y.value.iter()
                    .zip(&y_sd.value)
                    .map(|(&x, &y)| x - y)
                    .collect();
                
                let uy = Quantity { value: upper, unit: y_sd.unit.clone(), distribute: false, function: None };
                let ly = Quantity { value: lower, unit: y_sd.unit.clone(), distribute: false, function: None };
                Some(vec![ShadedBand::new(&x_sd, &uy, &x_sd, &ly, 0.5, Some(RangeType::PopSD.get_str().to_string()))?])
            },
            RangeType::SampleSD => {
                let (x_sd, y_sd)  = read_fill_points(
                    filesystem_control.get_average_fill_file(exp_num), 
                    x_type.get_str(), 
                    PlotTypes::SampleSD.get_str(), 
                    None,
                )?;
                let upper: Vec<f64> =  y.value.iter()
                    .zip(&y_sd.value)
                    .map(|(&x, &y)| x + y)
                    .collect();
                let lower: Vec<f64> =  y.value.iter()
                    .zip(&y_sd.value)
                    .map(|(&x, &y)| x - y)
                    .collect();
                
                let uy = Quantity { value: upper, unit: y_sd.unit.clone(), distribute: false, function: None };
                let ly = Quantity { value: lower, unit: y_sd.unit.clone(), distribute: false, function: None };
                Some(vec![ShadedBand::new(&x_sd, &uy, &x_sd, &ly, 0.5, Some(RangeType::SampleSD.get_str().to_string()))?])


            }, 
            RangeType::M80 => {
                let (ux,uy) = read_fill_points(
                    filesystem_control.get_average_fill_file(exp_num), 
                    x_type.get_str(), 
                    PlotTypes::Q090.get_str(), 
                    None,
                )?;
                let (lx,ly) = read_fill_points(
                    filesystem_control.get_average_fill_file(exp_num), 
                    x_type.get_str(), 
                    PlotTypes::Q010.get_str(), 
                    None,
                )?;
                Some(vec![ShadedBand::new(&ux, &uy, &lx, &ly, 0.5, Some(RangeType::M80.get_str().to_string()))?])

            },
            RangeType::M50 => {
                let (ux,uy) = read_fill_points(
                    filesystem_control.get_average_fill_file(exp_num), 
                    x_type.get_str(), 
                    PlotTypes::Q075.get_str(), 
                    None,
                )?;
                let (lx,ly) = read_fill_points(
                    filesystem_control.get_average_fill_file(exp_num), 
                    x_type.get_str(), 
                    PlotTypes::Q025.get_str(), 
                    None,
                )?;
                Some(vec![ShadedBand::new(&ux, &uy, &lx, &ly, 0.5, Some(RangeType::M50.get_str().to_string()))?])

            }
        };

        let (x_axis, x_order) = match x_type {
            PlotTypes::Time => (&inputs.time_temperature.times, true), 
            PlotTypes::Temp => (&inputs.time_temperature.temperatures, false),
            _ => {
                return Err(PlotError::Setup {
                source: "Wrong kind of x axis specified".into(),
                message: "Only time and temperature x-axes currently supported".into(),
            })}
        };

        let line = Line::new(&x, &y, 1.0, Some(format!("{} n/N filling",y_type.get_str())))?; 

        let plot = Plot::new(
            filesystem_control.continuous_graph_file_name_builder(
                exp_num, 
                x_type.get_str(), 
                y_type.get_str(), 
                band_type.get_file_name(), 
                None),
            2400, 
            1600, 
            x_axis, 
            None, 
            &Quantity { value: vec![0.0,1.1], unit: y.unit.clone(), distribute: false, function: None }, 
            Some("n/N filling".into()), 
            x_order,
            true,
            vec![line], 
            band,
            true
        )?; 
        plot.generate_plot()?;
        Ok(())
         
}

/// Plot mean recombination, retrapping, and filling counts per bin across all site families.
fn event_plot(
    filesystem_control: &FileSystemControl, 
    inputs: &ResolvedExperiment, 
    exp_num: usize) -> Result<(), PlotError> {
        let mut maximum = f64::NEG_INFINITY;
        let filters = EventFilters { place_1: None, place_2: None, state: None };
        let(x_lum, lum) = read_event_series(
            filesystem_control.get_average_event_file(exp_num), 
            EventSelection::Recombination, 
            filters)?;
        for val in &lum.value{
            maximum = maximum.max(*val);
        }

        let lumin = Line::new(&x_lum, &lum, 1.0, Some(format!("Luminescence")))?; 

        let(x_re, retrapping_q) = read_event_series(
            filesystem_control.get_average_event_file(exp_num), 
            EventSelection::Retrapping, 
            filters)?;
        for val in &retrapping_q.value{
            maximum = maximum.max(*val);
        }
        let retrap = Line::new(&x_re, &retrapping_q, 1.0, Some(format!("Retrapping")))?; 

        let(x_fil, fill) = read_event_series(
            filesystem_control.get_average_event_file(exp_num), 
            EventSelection::Filling, 
            filters)?;
          for val in &fill.value{
            maximum = maximum.max(*val);
        }
        let filling = Line::new(&x_fil, &fill, 1.0, Some(format!("filling")))?; 
        
        let lines = vec![lumin, retrap, filling];
        
    
        let plot = Plot::new(
            filesystem_control.get_default_event_graph(exp_num),  
            2400, 
            1600, 
            &inputs.time_temperature.times, 
            None, 
            &Quantity{value: vec![0.0,maximum], unit: lum.unit.clone(), distribute:false, function: None}, 
            Some("Normalised Events".into()),
            true,
            true,
            lines, 
            None,
            true,
        )?; 
        plot.generate_plot()?;
        Ok(())
         
}

/// Render the configured time-temperature control points to the experiment SVG path.
pub fn plot_time_temperature(filesystem_control: &FileSystemControl, inputs: &ResolvedExperiment, exp_num: usize) -> Result<(), PlotError> {
    
    let line = vec![Line::new(&inputs.time_temperature.times, &inputs.time_temperature.temperatures, 1.0, None)?]; 

    let plot = Plot::new(
            filesystem_control.get_time_temperature_graph(exp_num),  
            2400, 
            1600, 
            &inputs.time_temperature.times, 
            None, 
            &inputs.time_temperature.temperatures, 
            None,
            true,
            false, 
            line, 
            None,
            false,
        )?; 
        plot.generate_plot()?;
        Ok(())

}
    

/// Generate the standard mean, median, uncertainty-band, event, and thermal-history SVGs.
///
/// Reads consolidated Parquet results for the experiment. Plotting stops
/// at the first error; files already written remain available.
pub fn build_default_plots(filesystem_control: &FileSystemControl, inputs: &ResolvedExperiment, exp_num: usize) -> Result<(), PlotError> {

    continuous_plot(filesystem_control, PlotTypes::Time, PlotTypes::Mean, RangeType::None, inputs, exp_num,)?;
    continuous_plot(filesystem_control, PlotTypes::Time, PlotTypes::Mean, RangeType::PopSD, inputs, exp_num,)?;
    continuous_plot(filesystem_control, PlotTypes::Time, PlotTypes::Mean, RangeType::SampleSD, inputs, exp_num,)?;
    continuous_plot(filesystem_control, PlotTypes::Time, PlotTypes::Mean, RangeType::M80, inputs, exp_num,)?;
    continuous_plot(filesystem_control, PlotTypes::Time, PlotTypes::Mean, RangeType::M50, inputs, exp_num,)?;

    continuous_plot(filesystem_control, PlotTypes::Temp, PlotTypes::Mean, RangeType::None, inputs, exp_num,)?;
    continuous_plot(filesystem_control, PlotTypes::Temp, PlotTypes::Mean, RangeType::PopSD, inputs, exp_num,)?;
    continuous_plot(filesystem_control, PlotTypes::Temp, PlotTypes::Mean, RangeType::SampleSD, inputs, exp_num,)?;
    continuous_plot(filesystem_control, PlotTypes::Temp, PlotTypes::Mean, RangeType::M80, inputs, exp_num,)?;
    continuous_plot(filesystem_control, PlotTypes::Temp, PlotTypes::Mean, RangeType::M50, inputs, exp_num,)?;

    continuous_plot(filesystem_control, PlotTypes::Time, PlotTypes::Median, RangeType::None, inputs, exp_num,)?;
    continuous_plot(filesystem_control, PlotTypes::Temp, PlotTypes::Median, RangeType::None, inputs, exp_num,)?;

    event_plot(filesystem_control, inputs, exp_num)?;
    plot_time_temperature(filesystem_control, inputs, exp_num)?;

    Ok(())
}






