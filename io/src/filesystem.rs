// SPDX-FileCopyrightText: 2026 <Oliver A. Bramley; Technical University of Denmark>
//
// SPDX-License-Identifier: AGPL-3.0-only

//! Creation of the directory layout used by a simulation run.

use crate::errors::FilesystemError;
use std::{ffi::{OsStr, OsString}, fs, path::{Component, Path, PathBuf}};

/// Command-line usage displayed when a help flag is supplied.
const HELP: &str = 
"Usage: luminescence [OPTIONS]

Options:
  -f,  --folder      NAME    Experiment folder (default: automatic numbering)
  -r,  --repetitions NUMBER  Repetitions (default: 1000)
  -e,  --experiments NUMBER  Experiments (default: 1)
  -s,  --seed        NUMBER  Random seed (default: 0)
  -m,  --monte       NAME    Run/ Process/ Plot/ None a Monte Carlo Simulation,
                             Process and Plot require a folder 
                             to be specified (default: Run)
  -i,  --input       NAME    Input toml file (default: input.toml)
  -c,  --chron       NAME    Run/ Process/ Plot/ None a Thermochronology experiment, 
                             Process and Plot require a folder 
                             to be specified (default: None)
  -p,  --profiles    NUMBER  Number of profiles to test during a thermochronology experiment (default: 10000)
  -t,  --time        NAME    Thermochronology input toml file (default: chron_input.toml)
                             Restart inputs are discovered in the run folder
                             when --input / --time are omitted.
  -h,  --help                Show this help 

The original single positional experiment-folder name is also supported.";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
/// Holds the decision on what type of monte carlo 
/// or chronology run is to be completed
pub enum RunType {
    /// Runs the experiment type
    Run,
    /// Process results and plots graphs
    Process, 
    /// Just plots graphs
    Plot,
    /// Does not run 
    None,

} 
impl std::str::FromStr for RunType {
    type Err = String;
    /// Generates [`RunType`] from a string  
    fn from_str(value: &str) -> Result<Self, Self::Err> {
        match value.to_lowercase().as_str() {
            "run" => Ok(Self::Run),
            "process" => Ok(Self::Process),
            "plot" => Ok(Self::Plot),
            "none" => Ok(Self::None),
            _ => Err(format!(
                "invalid chronology stage {value:?}; expected run, process, or plot"
            )),
        }
    }
}


#[derive(Debug)]
/// Parsed run-directory, simulation-count, seed, and workflow command-line settings.
pub struct RunArguments {
    /// Requested experiment folder name; none selects automatic numbering.
    pub folder: Option<OsString>,
    /// Number of independent Monte Carlo repetitions per experiment; defaults to 1,000.
    pub repetitions: usize,
    /// Number of experiment configurations to resolve; defaults to one.
    pub experiments: usize,
    /// Base seed for reproducible simulation random streams; defaults to zero.
    pub seed: u64,
    /// Whether to run the Monte Carlo workflow; enabled by default.
    pub mc: RunType,
    /// Whether to run chronology inference; disabled by default.
    pub tc: RunType,
    /// Number of chronology profile trials; defaults to 10,000.
    pub profiles:usize,
    /// Optional simulation input filename; none uses `input.toml` or discovers it on restart.
    pub input_file: Option<OsString>,
    /// Optional chronology input filename; none uses `chron_input.toml` or discovers it on restart.
    pub chrono_input_file: Option<OsString>,
}

/// Parse run options, returning [`FilesystemError::Help`] after printing requested usage.
fn parse_arguments(arguments: impl IntoIterator<Item = OsString>) -> Result<RunArguments, FilesystemError> {
    let mut arguments = arguments.into_iter();
    let mut parsed = RunArguments {
        folder: None,
        repetitions: 1000,
        experiments: 1,
        seed: 0,
        mc: RunType::Run,
        tc: RunType::None,
        profiles:10000,
        input_file: None,
        chrono_input_file: None,
    };

    while let Some(argument) = arguments.next() {
        let flag = argument.to_str().unwrap_or("");
        match flag {
            "-h" | "--help" =>  {
                print!("{HELP}");
                return Err(FilesystemError::Help )
            },
            "-f" | "--folder" | "-r" | "--repetitions" | "-e" | "--experiments" |
            "-s" | "--seed"   | "-m" |"--monte"  |
            "--chron"|"-c" | "-p" | "--profiles" |
            "-i"  | "--input" | "-t" |  "--time" => {
                let value = arguments.next().ok_or_else(|| FilesystemError::ArgumentsIn { source: format!("missing value for {flag}")} )?;
                if value.to_string_lossy().starts_with('-') {
                    return Err(FilesystemError::ArgumentsIn { source: format!("expected a value for {flag}, got {value:?}")});
                }
                match flag {
                    "-f" | "--folder" => {
                        if parsed.folder.is_some() {
                            return Err(FilesystemError::ArgumentsIn { source: format!("experiment folder was specified more than once")});

                        }
                        parsed.folder = Some(value);
                    }
                    "-r" | "--repetitions" => parsed.repetitions = parse_number(flag, value).map_err(|source| FilesystemError::ArgumentsIn { source: source})?,
                    "-e" | "--experiments" => parsed.experiments = parse_number(flag, value).map_err(|source| FilesystemError::ArgumentsIn { source: source})?,
                    "-s" | "--seed" => parsed.seed = parse_number(flag, value).map_err(|source| FilesystemError::ArgumentsIn { source: source})?,
                    "-p" | "--profiles" => parsed.profiles = parse_number(flag, value).map_err(|source| FilesystemError::ArgumentsIn { source: source})?,
                    "-m" | "--monte" => {
                        parsed.mc = value
                            .to_str()
                            .ok_or_else(|| FilesystemError::ArgumentsIn {
                                source: format!("invalid text for {flag}: {value:?}"),
                            })?
                            .parse::<RunType>()
                            .map_err(|source| FilesystemError::ArgumentsIn { source })?
                    
                    },
                    "-c" | "--chron" => {
                        parsed.tc = value
                            .to_str()
                            .ok_or_else(|| FilesystemError::ArgumentsIn {
                                source: format!("invalid text for {flag}: {value:?}"),
                            })?
                            .parse::<RunType>()
                            .map_err(|source| FilesystemError::ArgumentsIn { source })?
                    },
                    "-i" | "--input" => { 
                        if parsed.input_file.is_some() {
                            return Err(FilesystemError::ArgumentsIn { source: format!("experiment input file was specified more than once")});

                        }
                        parsed.input_file = Some(value);
                    },
                    "-t" |  "--time" => { 
                        if parsed.chrono_input_file.is_some() {
                            return Err(FilesystemError::ArgumentsIn { source: format!("experiment input file was specified more than once")});
                        }
                        parsed.chrono_input_file = Some(value);
                    }
                    _ => unreachable!(),
                }
            }
            _ if !argument.to_string_lossy().starts_with('-') && parsed.folder.is_none() => {
                parsed.folder = Some(argument);
            }
            _ => return Err(FilesystemError::ArgumentsIn { source: format!("unknown argument {argument:?}; use --help for usage")})
           
        }
    }

    if parsed.repetitions == 0 || parsed.experiments == 0 {
        return Err(FilesystemError::ArgumentsIn { source: format!("repetitions, experiments, and traps must be positive")});
    }
    if matches!(parsed.folder, None) && ( 
        matches!(parsed.mc, RunType::Process) 
        || matches!(parsed.mc, RunType::Plot)
        || matches!(parsed.tc, RunType::Process) 
        || matches!(parsed.tc, RunType::Plot))
    {
        return Err(FilesystemError::ArgumentsIn { source: format!("If wanting to restart a run a folder must be specified")})
    }

    Ok(parsed)
}

/// Parse a typed command-line value and include its flag in conversion errors.
fn parse_number<T: std::str::FromStr>(flag: &str, value: OsString) -> Result<T, String> {
    value.to_str().and_then(|text| text.parse().ok())
        .ok_or_else(|| format!("invalid integer for {flag}: {value:?}"))
}

/// Create an error adapter that adds operation and path context to an I/O error.
fn operation_error(
    action: &'static str,
    path: &Path,
) -> impl FnOnce(std::io::Error) -> FilesystemError {
    let path = path.to_path_buf();
    move |source| FilesystemError::Operation {
        action,
        path,
        source,
    }
}
/// Require an experiment name to be exactly one normal path component.
///
/// This prevents absolute paths and traversal components from escaping the
/// workspace's `run/` directory.
fn validate_folder_name(name: &OsStr) -> bool {
    let path = Path::new(name);
    let mut components = path.components();
    
    matches!(components.next(), Some(Component::Normal(component)) if component == name) 
        && components.next().is_none()

}
/// Checks that the name of the given directory is in a valid format and exists
fn validate_given_name(run_directory: &Path, folder_name: Option<OsString>,) -> Result< Option<PathBuf>, FilesystemError>{
    
    match folder_name {
        Some(name) => { 
            if validate_folder_name(&name) {
                let experiment_directory = run_directory.join(name);
                match fs::create_dir(&experiment_directory) {
                    Result::Ok(()) => return Ok(Some(experiment_directory)),
                    Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => Ok(None),
                    Err(source) => {
                        return Err(FilesystemError::Operation {
                            action: "create experiment directory",
                            path: experiment_directory,
                            source,
                        })
                    }
                }
            } else { 
                Ok(None)
            }
        },      
        None => Ok(None),
    }
}

/// Create the run folder if needed and reserve an experiment folder within it.
///
/// A supplied name creates `run/<name>`. With no name or folder already exists,
///  the first available `run/experiment_N` directory is selected, starting at one. 
fn create_directory(starting_directory: &PathBuf, run_directory: &PathBuf, folder_name: Option<OsString>, input_file: &Option<OsString>) -> Result<(PathBuf, PathBuf, PathBuf), FilesystemError> {
    fs::create_dir_all(run_directory)
        .map_err(operation_error("create run directory", run_directory))?;

    let exp_dir = validate_given_name(run_directory, folder_name)?;
    let experiment_directory = match exp_dir {
        None => {
            let mut exp_dir = None;
            for number in 1..=usize::MAX {
                exp_dir = Some(run_directory.join(format!("experiment_{number}")));
                match exp_dir {
                    None => continue, 
                    Some(dir) => {
                        match fs::create_dir(&dir) {
                            Result::Ok(()) => {
                                exp_dir = Some(dir.clone()); 
                                break
                            },
                            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {
                                exp_dir = None; 
                                continue
                            },
                            Err(source) => {
                                return Err(FilesystemError::Operation {
                                    action: "create experiment directory",
                                    path: dir.clone(),
                                    source,
                                });
                            }
                        }
                    }
                }
            }
            match exp_dir {
                None => return  Err(FilesystemError::ExperimentNumberExhausted),
                Some(dir) => dir.clone(),
            } 
        }
        Some(dir) => dir
    };

    let temporary_directory = experiment_directory.join("tmp");
    fs::create_dir_all(&temporary_directory)
        .map_err(operation_error("create temporary directory", &temporary_directory))?;

    let input_file = match input_file {
        Some(filename) => {
            let name = filename.clone().into_string()
                .map_err(|_| 
                    FilesystemError::Operation {
                        action: "Could not convert filename to string", 
                        path: PathBuf::from("."), 
                        source: std::io::Error::new(
                            std::io::ErrorKind::InvalidInput,
                            "Not able to convert OSstring to string",)
                                })?;
                move_input_file(
                    &name, 
                    starting_directory, 
                    &experiment_directory, 
                    &temporary_directory)?
                }, 
            None => {
                move_input_file(
                    "input.toml", 
                    starting_directory, 
                    &experiment_directory, 
                    &temporary_directory)?
            }
    };

    return Ok((experiment_directory, temporary_directory, input_file))

}

/// Input kind used to distinguish configuration files without resolving experiments.
#[derive(Clone, Copy)]
enum InputKind {
    MonteCarlo,
    Chronology,
}

impl InputKind {
    /// Returns the Default input file name for a Monte Carlo or chronology experiment 
    fn default_name(self) -> &'static str {
        match self {
            Self::MonteCarlo => "input.toml",
            Self::Chronology => "chron_input.toml",
        }
    }
    /// Checks if a file has been specified overriding other defaults
    fn flag(self) -> &'static str {
        match self {
            Self::MonteCarlo => "--input",
            Self::Chronology => "--time",
        }
    }
    /// Looks in the file to check what options are there to match the file to its type
    fn matches(self, root: &toml::Table) -> bool {
        let monte_carlo = root.get("shared_settings").is_some_and(toml::Value::is_table);
        let chronology = ["setup", "measurement", "constraints", "random_profiles",
            "random_walk", "burn_in", "grid_options"]
            .iter().any(|key| root.get(*key).is_some_and(toml::Value::is_table));
        match self {
            Self::MonteCarlo => monte_carlo && !chronology,
            Self::Chronology => chronology && !monte_carlo,
        }
    }
}

/// Honor explicit filenames, otherwise prefer the default and discover by TOML sections.
/// Full configuration validation remains the responsibility of the input readers.
fn discover_input(
    directory: &Path,
    requested: Option<&OsStr>,
    kind: InputKind,
) -> Result<PathBuf, FilesystemError> {

    if let Some(name) = requested {
        let path = directory.join(name);
        if !path.is_file() {
            return Err(FilesystemError::Operation {
                action: "read input file",
                path,
                source: std::io::Error::new(std::io::ErrorKind::NotFound, "Not a regular file"),
            });
        }
        return Ok(path);
    }

    let matches = |path: &Path| -> Result<bool, FilesystemError> {
        let contents = fs::read_to_string(path)
            .map_err(operation_error("read input file", path))?;
        Ok(toml::from_str::<toml::Table>(&contents)
            .is_ok_and(|root| kind.matches(&root)))
    };
    let default = directory.join(kind.default_name());
    if default.is_file() && matches(&default)? {
        return Ok(default);
    }

    let mut candidates = Vec::new();
    for entry in fs::read_dir(directory)
        .map_err(operation_error("scan input directory", directory))? {
        let path = entry.map_err(operation_error("read directory entry", directory))?.path();
        if path.is_file()
            && path.extension().is_some_and(|ext| ext.eq_ignore_ascii_case("toml"))
            && matches(&path)? {
            candidates.push(path);
        }
    }
    candidates.sort();
    match candidates.as_slice() {
        [path] => Ok(path.clone()),
        [] => Err(FilesystemError::ArgumentsIn {
            source: format!("No {} input found in {}; specify {} explicitly",
                kind.default_name(), directory.display(), kind.flag()),
        }),
        _ => Err(FilesystemError::ArgumentsIn {
            source: format!("Multiple inputs matching {} in {}: {}; specify {} explicitly",
                kind.default_name(), directory.display(),
                candidates.iter().map(|p| p.file_name().unwrap().to_string_lossy())
                    .collect::<Vec<_>>().join(", "), kind.flag()),
        }),
    }
}

/// Verifies an existing run directory and its constituent parts
fn verify_directory(run_directory: &Path, folder_name: Option<OsString>, input_file: &Option<OsString>) -> Result<(PathBuf, PathBuf, PathBuf), FilesystemError> {
    let name = folder_name.ok_or_else(|| FilesystemError::ArgumentsIn {
        source: "A restart requires an experiment folder".into(),
    })?;
    if !validate_folder_name(&name) {
        return Err(FilesystemError::InvalidFolderName { name: name.into() });
    }
    let experiment_directory = run_directory.join(name);
    if !experiment_directory.is_dir() {
        return Err(FilesystemError::Operation {
            action: "open experiment directory",
            path: experiment_directory,
            source: std::io::Error::new(std::io::ErrorKind::NotFound, "Not an existing directory"),
        });
    }
    let input_file = discover_input(&experiment_directory, input_file.as_deref(), InputKind::MonteCarlo)?;
    let temporary_directory = experiment_directory.join("tmp");
    fs::create_dir_all(&temporary_directory)
        .map_err(operation_error("create temporary directory", &temporary_directory))?;
    Ok((experiment_directory, temporary_directory, input_file))
}


/// Moves an input file into the experiment folder
pub fn move_input_file(
    name: &str, 
    starting_directory: &PathBuf, 
    experiment_directory: &PathBuf, 
    temporary_directory: &PathBuf, 
) -> Result<PathBuf, FilesystemError> 
{
    let source_input = starting_directory.join(name);
    if !source_input.is_file() {
        return Err(FilesystemError::Operation {
            action: "read input file",
            path: source_input,
            source: std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                "Not a regular file",
            ),
        })
    }

    let destination_input = experiment_directory.join(name);
    if let Err(source) = fs::copy(&source_input, &destination_input) {
        let _ = fs::remove_dir(&temporary_directory);
        let _ = fs::remove_dir(&experiment_directory);
        return Err(FilesystemError::Operation {
            action: "copy input file to",
            path: destination_input,
            source,
        })
    }
    return Ok(destination_input)

}



/// Holds the name of the execution folder and is then used to 
/// generate all subdirectories and files
pub struct FileSystemControl {
    /// Root directory for this run's copied inputs, consolidated data, and plots.
    pub experiment_directory: PathBuf,
    /// Directory for per-repetition and accepted-profile streams.
    pub temporary_directory: PathBuf, 
    /// Path to the copied simulation input file.
    pub input_file: PathBuf,
    /// Path to the copied chronology input, when that workflow is enabled.
    pub chron_input_file: Option<PathBuf>,

}

impl FileSystemControl {
    /// Prepare an experiment folder beneath the current directory's `run/` folder.
    ///
    /// A supplied name creates `run/<name>`. With no name, the first available
    /// `run/experiment_N` directory is selected, starting at one. The new
    /// experiment directory contains `tmp/` and a copy of the original
    /// `input.toml` or t.
    pub fn start() -> Result<(Self, RunArguments) , FilesystemError> {
        
        let arguments = parse_arguments(std::env::args_os().skip(1))?;  

        let starting_directory = std::env::current_dir()
            .map_err(|source| FilesystemError::Operation {
                action: "determine current directory",
                path: PathBuf::from("."),
                source,
        })?;
        let run_directory = starting_directory.join("run"); 
        fs::create_dir_all(run_directory.clone())
            .map_err(operation_error("create run directory", &run_directory.clone()))?;
        
        let folder = arguments.folder.clone();
        
        let (experiment_directory,temporary_directory,input_file) =  if matches!(arguments.mc, RunType::Process) 
            || matches!(arguments.mc, RunType::Plot)
            || matches!(arguments.tc, RunType::Process) 
            || matches!(arguments.tc, RunType::Plot) 
        {
            verify_directory(&run_directory, folder, &arguments.input_file)
        } else {
            create_directory(&starting_directory, &run_directory, folder, &arguments.input_file)
        }?;
        
        let chron_input_file = match arguments.tc {
            RunType::Process | RunType::Plot => Some(discover_input(
                &experiment_directory,
                arguments.chrono_input_file.as_deref(),
                InputKind::Chronology,
            )?),
            RunType::Run => { 
                match &arguments.chrono_input_file {
                    Some(filename) => {
                        let name = filename.clone().into_string()
                            .map_err(|_| 
                                FilesystemError::Operation {
                                    action: "Could not convert filename to string", 
                                    path: PathBuf::from("."), 
                                    source: std::io::Error::new(
                                        std::io::ErrorKind::InvalidInput,
                                        "Not able to convert OSstring to string",)
                        })?;
                    Some(
                        move_input_file(
                            &name, 
                            &starting_directory, 
                            &experiment_directory, 
                            &temporary_directory)?
                        )
                    }, 
                None => {
                    Some(
                        move_input_file(
                            "chron_input.toml", 
                            &starting_directory, 
                            &experiment_directory, 
                            &temporary_directory)?
                    )
                }
            }},
            RunType::None => None
        };
        
        let filesystem = Self {
            experiment_directory,
            temporary_directory, 
            input_file,
            chron_input_file,
        };

        Ok((filesystem,arguments))

    }
    /// Returns the input file path
    pub fn get_input(&self) -> &PathBuf {
        &self.input_file
    }
    /// Returns the thermochronology input file or an error 
    /// if not specified 
    pub fn get_chron(&self) -> Result<&PathBuf, String> {
        
        match &self.chron_input_file {
            Some(chron_input_file) => Ok(&chron_input_file),
            None => Err("Chronology input file requested but has not been specified".to_string())
        }
    }
    /// Returns the temporary folder
    pub fn get_tmp(&self) -> &PathBuf {
        &self.temporary_directory
    }

    /// Generate temporary monte carlo file name
    pub fn get_temp_mc_file(&self, exp_num: usize, rep_num: usize)-> PathBuf {

        self.temporary_directory.join(
            format!(
                "experiment_results_{exp_num}_{rep_num}.bin.zst"
        ))

    }
    /// Returns a vector of all the temporary files for a given experiment number
    pub fn get_all_temp_mc_files(&self, exp_num: usize, rep_num: usize) -> Vec<PathBuf>{

        (0..rep_num)
            .map(|r| 
                self.temporary_directory.join(
                format!(
                    "experiment_results_{exp_num}_{r}.bin.zst"
                ))
            )
            .collect::<Vec<PathBuf>>()

    }

    /// Return the Parquet fill-statistics path for the zero-based experiment index.
    pub fn get_average_fill_file(&self, exp_num: usize,) -> PathBuf {
        self.experiment_directory.join(
            format!(
                "average_fill_{exp_num}.parquet"
        ))
    }

    /// Return the Parquet event-count path for the zero-based experiment index.
    pub fn get_average_event_file(&self, exp_num: usize,) -> PathBuf {
        self.experiment_directory.join(
            format!(
                "average_event_{exp_num}.parquet"
        ))
    }
    /// Build an SVG filename from the experiment, axes, optional range, and repetition selection.
    ///
    /// One selected repetition adds its count to the name; multiple selections use
    /// the rolling-averages label. This method only constructs a path.
    pub fn continuous_graph_file_name_builder(&self, 
        exp_num: usize, 
        x_axis: &str, 
        y_axis: &str, 
        range: Option<&str>,
        reps: Option<Vec<usize>>
    )-> PathBuf {
       
        let range = match range{
            None => "".into(),
            Some(range) => format!("_with_{range}_range")
        };
        let reps = match reps{
            None => "".into(),
            Some(reps) => {
                if reps.len() == 1{
                    format!("_after_{}_reps", reps[0])
                } else {
                    "rolling_averages".into()
                }
            }
        };

        self.experiment_directory.join(
            format!(
                "{y_axis}_fill_vs_{x_axis}{range}{reps}_exp_{exp_num}.svg"
        ))
    }

    /// Return the default fill SVG path for an experiment.
    pub fn get_default_mean_fill_graph(&self, exp_num: usize,) -> PathBuf {
        self.experiment_directory.join(
            format!(
                "average_fill_{exp_num}.svg"
        ))
    }
    /// Return the default fill SVG path, currently shared with the mean graph.
    pub fn get_default_median_fill_graph(&self, exp_num: usize,) -> PathBuf {
        self.experiment_directory.join(
            format!(
                "average_fill_{exp_num}.svg"
        ))
    }

    /// Return the default event-series SVG path for an experiment.
    pub fn get_default_event_graph(&self, exp_num: usize,) -> PathBuf {
        self.experiment_directory.join(
            format!(
                "average_event_{exp_num}.svg"
        ))
    }

    /// Return the time-temperature SVG path for an experiment.
    pub fn get_time_temperature_graph(&self, exp_num: usize,) -> PathBuf {
        self.experiment_directory.join(
            format!(
                "time_temperature_{exp_num}.svg"
        ))
    }

    /// Return the Zstandard-compressed accepted-profile stream path under the temporary directory.
    pub fn get_temporary_chronology_file(&self,) -> PathBuf {
         self.temporary_directory.join(
            format!(
                "temp_chronology_results.bin.zst"
        ))
    }

    /// Return the occupancy-grid CSV path in the experiment directory.
    pub fn get_chronology_grid_file(&self,) -> PathBuf {
         self.experiment_directory.join(
            format!(
               "profile_grid.csv"
        ))
    }
    /// Return the accepted-profile ensemble SVG path.
    pub fn get_accepted_profile_file(&self,) -> PathBuf {
         self.experiment_directory.join(
            format!(
                "accepted_profiles.svg"
        ))
    }

    /// Return the profile occupancy heatmap SVG path.
    pub fn get_profile_heatmap_file(&self,) -> PathBuf {
         self.experiment_directory.join(
            format!(
                "profile_heatmap.svg"
        ))
    }

    /// Return the continuous data for an experiment in a csv
    pub fn get_continuous_csv_file(&self, exp_num: usize,)-> PathBuf {
         self.experiment_directory.join(
            format!(
                "average_fill_{exp_num}.csv"
        ))
    }




}




#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{SystemTime, UNIX_EPOCH};

     /// Convert string arguments to OS strings and invoke the argument parser for tests.
    fn parse(arguments: &[&str]) -> Result<RunArguments, FilesystemError> {
        parse_arguments(arguments.iter().map(OsString::from))
    }

    #[test]
    /// Verify that parses flags in any order.
    fn parses_flags_in_any_order() {
        let args = parse(&["-s", "42", "-e", "3", "-f", "my run", "-r", "2000"])
            .unwrap();
        assert_eq!(args.folder, Some(OsString::from("my run")));
        assert_eq!((args.repetitions, args.experiments, args.seed), (2000, 3, 42));
        let args = parse(&["--folder", "long", "--repetitions", "2", "--experiments", "4",
            "--seed", "5"]).unwrap();
        assert_eq!((args.repetitions, args.experiments, args.seed), (2, 4, 5));
    }

    #[test]
    /// Verify that preserves defaults and supports help and original folder argument.
    fn preserves_defaults_and_supports_help_and_original_folder_argument() {
        let args = parse(&[]).unwrap();
        assert!(args.folder.is_none());
        assert_eq!((args.repetitions, args.experiments, args.seed), (1000, 1, 0));
        assert_eq!(parse(&["old_folder"]).unwrap().folder, Some("old_folder".into()));
        assert!(matches!(parse(&["--help"]), Err(FilesystemError::Help)));
        assert!(matches!(parse(&["-h"]), Err(FilesystemError::Help)));
    }

    #[test]
    /// Verify that rejects missing invalid and unknown arguments.
    fn rejects_missing_invalid_and_unknown_arguments() {
        for args in [vec!["-r"], vec!["-r", "abc"], vec!["-e", "0"],
            vec!["-s", "-1"], vec!["-r", "0"], vec!["-t"], vec!["--unknown"],
            vec!["-f", "-r", "2"], vec!["one", "two"], vec!["one", "-f", "two"]] {
            assert!(parse(&args).is_err(), "should reject {args:?}");
        }
    }


    /// Create a temporary working-directory fixture containing a minimal input file.
    fn temporary_starting_directory(label: &str) -> PathBuf {
        let unique = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .expect("system clock should follow the Unix epoch")
            .as_nanos();
        let directory = std::env::temp_dir().join(format!(
            "mcrustlum_filesystem_{label}_{}_{}",
            std::process::id(),
            unique,
        ));
        fs::create_dir(&directory).unwrap();
        fs::write(directory.join("input.toml"), "[cube]\nx = 1.0\n").unwrap();
        fs::write(
            directory.join("chron_input.toml"),
            "[chronology]\nprofiles = 1\n",
        )
        .unwrap();
        directory
    }

    #[test]
    /// Verify that named experiment contains tmp and an input copy.
    fn named_experiment_contains_tmp_and_an_input_copy() {
        let starting_directory = temporary_starting_directory("named");

        let (experiment_directory, temporary_directory, input_file) = create_directory(
            &starting_directory,
            &starting_directory.join("run"),
            Some("my_experiment".into()),
            &None,
        ).unwrap();
        assert_eq!(input_file, experiment_directory.join("input.toml"));

        assert_eq!(
            experiment_directory,
            starting_directory.join("run/my_experiment")
        );
        let copied = move_input_file(
            "chron_input.toml", &starting_directory, &experiment_directory, &temporary_directory,
        ).unwrap();
        assert_eq!(copied, experiment_directory.join("chron_input.toml"));
        assert!(starting_directory.join("input.toml").is_file());
        assert!(starting_directory.join("chron_input.toml").is_file());
        assert!(temporary_directory.is_dir());
        assert_eq!(
            fs::read_to_string(experiment_directory.join("input.toml")).unwrap(),
            "[cube]\nx = 1.0\n"
        );
        assert_eq!(
            fs::read_to_string(experiment_directory.join("chron_input.toml")).unwrap(),
            "[chronology]\nprofiles = 1\n"
        );
        fs::remove_dir_all(starting_directory).unwrap();
    }

    #[test]
    /// Verify that unnamed experiments use the first available number.
    fn unnamed_experiments_use_the_first_available_number() {
        let starting_directory = temporary_starting_directory("numbered");
        fs::create_dir(starting_directory.join("run")).unwrap();
        fs::create_dir(starting_directory.join("run/experiment_1")).unwrap();

        let (experiment_directory, _, _) = create_directory(
            &starting_directory, &starting_directory.join("run"), None, &None,
        ).unwrap();

        assert_eq!(
            experiment_directory,
            starting_directory.join("run/experiment_2")
        );
        fs::remove_dir_all(starting_directory).unwrap();
    }

    #[test]
    /// Verify that nested names and existing experiments fall back to automatic numbering.
    fn nested_names_and_existing_experiments_use_automatic_numbering() {
        let starting_directory = temporary_starting_directory("invalid");
        let run_directory = starting_directory.join("run");

        assert!(!validate_folder_name(OsStr::new("parent/child")));
        let (invalid, _, _) = create_directory(
            &starting_directory, &run_directory, Some("parent/child".into()), &None,
        ).unwrap();
        assert_eq!(invalid, run_directory.join("experiment_1"));
        assert!(!run_directory.join("parent").exists());

        let (named, _, _) = create_directory(
            &starting_directory, &run_directory, Some("existing".into()), &None,
        ).unwrap();
        let preserved = named.join("input.toml");
        fs::write(&preserved, "existing input must remain unchanged").unwrap();
        assert_eq!(named, run_directory.join("existing"));
        let (existing, _, _) = create_directory(
            &starting_directory, &run_directory, Some("existing".into()), &None,
        ).unwrap();
        assert_eq!(fs::read_to_string(preserved).unwrap(), "existing input must remain unchanged");
        assert_eq!(existing, run_directory.join("experiment_2"));
        assert!(named.is_dir());

        fs::remove_dir_all(starting_directory).unwrap();
    }

    #[test]
    /// Verify that a missing input reports its source path and leaves the prepared directories.
    fn missing_input_reports_source_path() {
        let starting_directory = temporary_starting_directory("missing_input");
        let input_path = starting_directory.join("input.toml");
        fs::remove_file(&input_path).unwrap();
        let experiment_directory = starting_directory.join("run/experiment_1");
        let temporary_directory = experiment_directory.join("tmp");
        let error = create_directory(
            &starting_directory, &starting_directory.join("run"), None, &None,
        ).unwrap_err();

        match error {
            FilesystemError::Operation { action, path, source } => {
                assert_eq!(action, "read input file");
                assert_eq!(path, input_path);
                assert_eq!(source.kind(), std::io::ErrorKind::InvalidInput);
            }
            other => panic!("unexpected error: {other:?}"),
        }
        assert!(temporary_directory.is_dir());
        assert!(!experiment_directory.join("input.toml").exists());
        fs::remove_dir_all(starting_directory).unwrap();
    }

    #[test]
    /// Verify that both kinds of input file can be found and that defaults are preferred.
    fn discovers_both_kinds_and_prefers_defaults() {
        let directory = std::env::temp_dir().join(format!("restart_discovery_{}", std::process::id()));
        fs::create_dir_all(&directory).unwrap();
        fs::write(directory.join("simulation.toml"), "[shared_settings]\nexperiment_list = []").unwrap();
        fs::write(directory.join("history.toml"), "[setup]\nprofile_generation = 'W'").unwrap();
        fs::write(directory.join("unrelated.toml"), "[package]\nname = 'example'").unwrap();
        fs::write(directory.join("broken.toml"), "not valid toml").unwrap();
        assert_eq!(discover_input(&directory, None, InputKind::MonteCarlo).unwrap(), directory.join("simulation.toml"));
        assert_eq!(discover_input(&directory, None, InputKind::Chronology).unwrap(), directory.join("history.toml"));
        // A misleading default name must not override content-based identification.
        fs::write(directory.join("input.toml"), "[setup]").unwrap();
        assert_eq!(discover_input(&directory, None, InputKind::MonteCarlo).unwrap(), directory.join("simulation.toml"));
        assert!(discover_input(&directory, None, InputKind::Chronology).unwrap_err().to_string().contains("--time"));
        fs::write(directory.join("input.toml"), "[shared_settings]").unwrap();
        assert_eq!(discover_input(&directory, None, InputKind::MonteCarlo).unwrap(), directory.join("input.toml"));
        assert_eq!(discover_input(&directory, Some(OsStr::new("simulation.toml")), InputKind::MonteCarlo).unwrap(), directory.join("simulation.toml"));
        // Explicit missing files must fail rather than silently selecting another file.
        assert!(discover_input(&directory, Some(OsStr::new("missing.toml")), InputKind::MonteCarlo).is_err());
        fs::remove_file(directory.join("input.toml")).unwrap();
        fs::write(directory.join("second.toml"), "[shared_settings]").unwrap();
        let message = discover_input(&directory, None, InputKind::MonteCarlo).unwrap_err().to_string();
        assert!(message.contains("second.toml") && message.contains("simulation.toml") && message.contains("--input"));
        fs::remove_dir_all(directory).unwrap();
    }

    #[test]
    /// Verify that a restarted run needs a folder that contains input files
    fn restart_requires_existing_folder_and_reports_missing_inputs() {
        let directory = std::env::temp_dir().join(format!("restart_missing_{}", std::process::id()));
        fs::create_dir_all(&directory).unwrap();
        assert!(verify_directory(&directory, Some("missing".into()), &None).is_err());
        assert!(!directory.join("missing").exists());
        assert!(verify_directory(&directory, Some("../escape".into()), &None).is_err());
        assert!(discover_input(&directory, None, InputKind::MonteCarlo).unwrap_err().to_string().contains("No input.toml"));
        fs::write(directory.join("custom.toml"), "[shared_settings]").unwrap();
        let (experiment, temporary, input) = verify_directory(directory.parent().unwrap(), Some(directory.file_name().unwrap().into()), &None).unwrap();
        assert_eq!(experiment, directory);
        assert!(temporary.is_dir());
        assert_eq!(input, directory.join("custom.toml"));
        fs::remove_dir_all(directory).unwrap();
    }
}
