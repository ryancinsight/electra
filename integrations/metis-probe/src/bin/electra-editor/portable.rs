//! Unix presenter for the shared Metis framebuffer and Workbench commands.
use electra_metis_probe::workbench::Workbench;
use electra_schematic::Schematic;
use metis_core::input::Key as MetisKey;
use metis_platform::{
    Color, Framebuffer,
    typeface::{TextSize, TextStyle, draw_text},
};
use minifb::{InputCallback, Key as WindowKey, MouseButton, MouseMode, Window, WindowOptions};
use std::{
    collections::VecDeque,
    error::Error,
    path::PathBuf,
    sync::{Arc, Mutex},
    time::{Duration, Instant},
};

const WIDTH: usize = 960;
const HEIGHT: usize = 650;

fn draw(frame: &mut Framebuffer, workbench: &Workbench<'_>, status: &str, command: &str) {
    frame.clear(Color::rgba(21, 28, 39, 255));
    let style = TextStyle::new(
        Color::WHITE,
        TextSize::new(15.).expect("positive text size"),
    );
    let mut text = |x, y, value: &str| draw_text(frame, x, y, value, style);
    text(16, 12, "Electra / portable Metis presenter");
    text(16, 44, "Sheet / component.pin       Net");
    for (index, id) in workbench.list().rows().iter().enumerate() {
        let sheet = workbench
            .schematic()
            .sheet_of(id.instance)
            .unwrap_or("(root)");
        let net = workbench
            .schematic()
            .probe_pin(*id)
            .map_or("unwired".to_owned(), |(net, label)| {
                format!("{}  {}", net.0, label.unwrap_or(""))
            });
        text(
            16,
            72 + i32::try_from(index).expect("row index fits i32") * 22,
            &format!("  {sheet} / {}.{}     {net}", id.instance, id.pin),
        );
    }
    text(380, 44, "Portable OS window / real Metis framebuffer");
    text(380, 68, "Use the operating-system keyboard; Escape closes.");
    text(16, 590, status);
    text(16, 620, &format!("Command > {command}"));
}

enum InputEvent {
    Character(char),
    Key(WindowKey),
}

struct OrderedInput(Arc<Mutex<VecDeque<InputEvent>>>);

fn is_command_character(character: char) -> bool {
    !character.is_control() && !(('\u{f700}'..='\u{f8ff}').contains(&character))
}

impl InputCallback for OrderedInput {
    fn add_char(&mut self, unicode: u32) {
        if let (Some(character), Ok(mut pending)) = (char::from_u32(unicode), self.0.lock())
            && is_command_character(character)
        {
            pending.push_back(InputEvent::Character(character));
        }
    }

    fn set_key_state(&mut self, key: WindowKey, pressed: bool) {
        if pressed
            && matches!(
                key,
                WindowKey::Enter
                    | WindowKey::Backspace
                    | WindowKey::Escape
                    | WindowKey::Home
                    | WindowKey::Down
                    | WindowKey::Up
            )
            && let Ok(mut pending) = self.0.lock()
        {
            pending.push_back(InputEvent::Key(key));
        }
    }
}

fn navigation_key(key: WindowKey) -> Option<MetisKey> {
    match key {
        WindowKey::Home => Some(MetisKey::Home),
        WindowKey::Down => Some(MetisKey::ArrowDown),
        WindowKey::Up => Some(MetisKey::ArrowUp),
        _ => None,
    }
}

pub(super) fn run() -> Result<(), Box<dyn Error>> {
    let path = PathBuf::from(
        std::env::args_os()
            .nth(1)
            .ok_or("usage: electra-editor PROJECT.elcp")?,
    );
    let mut model = Schematic::default();
    let mut workbench = Workbench::new(&mut model);
    let mut frame = Framebuffer::new(u32::try_from(WIDTH)?, u32::try_from(HEIGHT)?)?;
    let mut status = String::from("Portable presenter ready");
    draw(&mut frame, &workbench, &status, "");
    let mut window = Window::new(
        "Electra schematic editor",
        WIDTH,
        HEIGHT,
        WindowOptions::default(),
    )?;
    window.set_target_fps(20);
    let input = Arc::new(Mutex::new(VecDeque::new()));
    window.set_input_callback(Box::new(OrderedInput(Arc::clone(&input))));
    let deadline = std::env::var("ELECTRA_PORTABLE_AUTOCLOSE_MS")
        .ok()
        .and_then(|value| value.parse::<u64>().ok())
        .map(|milliseconds| Instant::now() + Duration::from_millis(milliseconds));
    let mut command = String::new();
    let mut pointer_down = false;
    let mut close_requested = false;
    println!("Desktop window ready");
    while window.is_open() && !close_requested {
        let mut repaint = false;
        {
            let mut pending = input
                .lock()
                .map_err(|_| std::io::Error::other("text input queue is poisoned"))?;
            while let Some(event) = pending.pop_front() {
                match event {
                    InputEvent::Character(character) => {
                        command.push(character);
                        repaint = true;
                    }
                    InputEvent::Key(WindowKey::Enter) if !command.is_empty() => {
                        status = workbench
                            .execute(&command, &path)
                            .unwrap_or_else(|error| format!("Error: {error}"));
                        println!("{status}");
                        command.clear();
                        repaint = true;
                    }
                    InputEvent::Key(WindowKey::Backspace) => {
                        command.pop();
                        repaint = true;
                    }
                    InputEvent::Key(WindowKey::Escape) => close_requested = true,
                    InputEvent::Key(key) => {
                        if navigation_key(key).is_some_and(|key| workbench.navigate(key)) {
                            repaint = true;
                        }
                    }
                }
            }
        }
        if close_requested {
            break;
        }
        let pointer = window.get_mouse_pos(MouseMode::Discard);
        let pressed = window.get_mouse_down(MouseButton::Left);
        if pressed && !pointer_down {
            if let Some((x, y)) = pointer {
                workbench
                    .press([f64::from(x), f64::from(y) - 72.])
                    .map_err(std::io::Error::other)?;
                pointer_down = true;
                repaint = true;
            }
        } else if !pressed && pointer_down {
            if let Some((x, y)) = pointer {
                workbench
                    .release([f64::from(x), f64::from(y) - 72.])
                    .map_err(std::io::Error::other)?;
                pointer_down = false;
                repaint = true;
            }
        }
        if repaint {
            draw(&mut frame, &workbench, &status, &command);
        }
        window.update_with_buffer(frame.pixels(), WIDTH, HEIGHT)?;
        if deadline.is_some_and(|limit| Instant::now() >= limit) {
            break;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::is_command_character;

    #[test]
    fn accepts_unicode_text_except_macos_function_keys() {
        assert!(is_command_character('\u{03a9}'));
        assert!(is_command_character('\u{10437}'));
        assert!(!is_command_character('\u{f701}'));
        assert!(!is_command_character('\n'));
    }
}
