use super::mcscanx_common::Engine;

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    super::mcscanx_pages::setup_one_step(
        builder,
        window,
        "OneStep MCScanX (Pure Java)",
        Engine::Java,
    )
}
