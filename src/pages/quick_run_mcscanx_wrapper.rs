use super::mcscanx_common::Engine;

pub fn setup(builder: &gtk::Builder, window: &gtk::Window) -> Result<(), String> {
    super::mcscanx_pages::setup_quick(
        builder,
        window,
        "Quick Run MCScanX Wrapper",
        Engine::External,
    )
}
