//! Metis native schematic editor. Run with the project snapshot path.
#[cfg(windows)]
mod windows;
#[cfg(windows)]
fn main() -> Result<(), Box<dyn std::error::Error>> {
    windows::run()
}
#[cfg(unix)]
mod portable;
#[cfg(unix)]
fn main() -> Result<(), Box<dyn std::error::Error>> {
    portable::run()
}
