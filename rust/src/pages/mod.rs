use std::any::Any;
use std::cell::{Cell, RefCell};
use std::rc::Rc;
use std::sync::mpsc::{self, TryRecvError};
use std::time::Duration;

use gtk::glib;
use gtk::prelude::*;

pub mod file_line_count;

pub fn is_implemented(title: &str) -> bool {
    matches!(title, "File Line Count")
}

pub fn setup(builder: &gtk::Builder, window: &gtk::Window, title: &str) -> Result<(), String> {
    match title {
        "File Line Count" => file_line_count::setup(builder, window),
        _ => Err(format!("No Rust controller registered for '{title}'")),
    }
}

/// Runs a worker on a thread and delivers its result back on the GTK main
/// thread. It mirrors `GxfPageController.run_in_background`: the Run button is
/// disabled while busy and the progress bar pulses until the worker finishes.
#[derive(Clone)]
pub struct RunState {
    busy: Rc<Cell<bool>>,
    run_button: gtk::Button,
    progress_bar: gtk::ProgressBar,
    pulse: Rc<RefCell<Option<glib::SourceId>>>,
}

impl RunState {
    pub fn new(run_button: gtk::Button, progress_bar: gtk::ProgressBar) -> Self {
        Self {
            busy: Rc::new(Cell::new(false)),
            run_button,
            progress_bar,
            pulse: Rc::new(RefCell::new(None)),
        }
    }

    pub fn run<T, F, G>(&self, work: F, done: G)
    where
        T: Send + 'static,
        F: FnOnce() -> Result<T, String> + Send + 'static,
        G: FnOnce(Result<T, String>) + 'static,
    {
        if self.busy.replace(true) {
            return;
        }

        self.run_button.set_sensitive(false);
        self.progress_bar.set_fraction(0.0);
        let bar = self.progress_bar.clone();
        let pulse_id = glib::timeout_add_local(Duration::from_millis(100), move || {
            bar.pulse();
            glib::ControlFlow::Continue
        });
        *self.pulse.borrow_mut() = Some(pulse_id);

        let (sender, receiver) = mpsc::channel::<Result<T, String>>();
        std::thread::spawn(move || {
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(work))
                .unwrap_or_else(|payload| Err(panic_payload(payload)));
            let _ = sender.send(result);
        });

        let state = self.clone();
        let mut done = Some(done);
        glib::timeout_add_local(Duration::from_millis(40), move || {
            match receiver.try_recv() {
                Ok(result) => {
                    if let Some(done) = done.take() {
                        state.finish();
                        done(result);
                    }
                    glib::ControlFlow::Break
                }
                Err(TryRecvError::Empty) => glib::ControlFlow::Continue,
                Err(TryRecvError::Disconnected) => {
                    if let Some(done) = done.take() {
                        state.finish();
                        done(Err("background worker stopped unexpectedly".to_string()));
                    }
                    glib::ControlFlow::Break
                }
            }
        });
    }

    fn finish(&self) {
        if let Some(source) = self.pulse.borrow_mut().take() {
            source.remove();
        }
        self.progress_bar.set_fraction(0.0);
        self.run_button.set_sensitive(true);
        self.busy.set(false);
    }
}

fn panic_payload(payload: Box<dyn Any + Send>) -> String {
    if let Some(message) = payload.downcast_ref::<&str>() {
        (*message).to_string()
    } else if let Some(message) = payload.downcast_ref::<String>() {
        message.clone()
    } else {
        "background worker panicked".to_string()
    }
}
