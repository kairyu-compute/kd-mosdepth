use std::process::ExitCode;

use corgicov::cli::{parse_args, CliAction};
use corgicov::coverage::run;

fn main() -> ExitCode {
    match parse_args(std::env::args()) {
        Ok(CliAction::PrintHelp(msg)) => {
            print!("{msg}");
            ExitCode::SUCCESS
        }
        Ok(CliAction::PrintVersion(msg)) => {
            println!("{msg}");
            ExitCode::SUCCESS
        }
        Ok(CliAction::Run(cfg)) => match run(&cfg) {
            Ok(()) => ExitCode::SUCCESS,
            Err(err) => {
                eprintln!("{err}");
                ExitCode::from(1)
            }
        },
        Err(err) => {
            eprintln!("{}", err.message);
            ExitCode::from(err.code as u8)
        }
    }
}
