use std::cell::{Cell, RefCell};
use std::rc::Rc;
use std::time::Duration;

use gtk::glib;
use gtk::prelude::*;
use rand::seq::SliceRandom;

const PREFIX: &str = "[Random]";
const SPIN_STEPS: u32 = 18;
const SPIN_INTERVAL_MS: u64 = 60;

pub(crate) fn parse_items(text: &str) -> Vec<String> {
    text.lines()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .map(ToOwned::to_owned)
        .collect()
}

pub(crate) fn remaining_items(items: &[String], choice: &str) -> Vec<String> {
    items
        .iter()
        .filter(|item| item.as_str() != choice)
        .cloned()
        .collect()
}

fn choose_item(items: &[String]) -> Option<String> {
    items.choose(&mut rand::thread_rng()).cloned()
}

fn widget<T: IsA<glib::Object>>(builder: &gtk::Builder, name: &str) -> Result<T, String> {
    builder
        .object::<T>(name)
        .ok_or_else(|| format!("Random Item/Figure Select page is missing widget #{name}"))
}

fn append_log(view: &gtk::TextView, message: &str) {
    let buffer = view.buffer();
    let mut end = buffer.end_iter();
    buffer.insert(&mut end, message);
    buffer.insert(&mut end, "\n");
    let mark_end = buffer.end_iter();
    let mark = buffer.create_mark(None, &mark_end, false);
    view.scroll_mark_onscreen(&mark);
}

fn set_result(view: &gtk::TextView, text: &str) {
    view.buffer().set_text(text);
}

pub fn setup(builder: &gtk::Builder, _window: &gtk::Window) -> Result<(), String> {
    let items_view = widget::<gtk::TextView>(builder, "items_textview")?;
    let result_label = widget::<gtk::Label>(builder, "result_label")?;
    let status_label = widget::<gtk::Label>(builder, "status_label")?;
    let select_button = widget::<gtk::Button>(builder, "select_btn")?;
    let clear_button = widget::<gtk::Button>(builder, "clear_btn")?;
    let remove_check = widget::<gtk::CheckButton>(builder, "remove_check")?;
    let result_view = widget::<gtk::TextView>(builder, "result_textview")?;
    let log_view = widget::<gtk::TextView>(builder, "log_textview")?;

    let spinning = Rc::new(Cell::new(false));
    let active_source: Rc<RefCell<Option<glib::SourceId>>> = Rc::new(RefCell::new(None));

    {
        let items_view = items_view.clone();
        let result_label = result_label.clone();
        let status_label = status_label.clone();
        let select_button = select_button.clone();
        let spinning = spinning.clone();
        let active_source = active_source.clone();
        clear_button.connect_clicked(move |_| {
            if let Some(source) = active_source.borrow_mut().take() {
                source.remove();
            }
            spinning.set(false);
            select_button.set_sensitive(true);
            items_view.buffer().set_text("");
            result_label.set_text("");
            status_label.set_text("");
        });
    }

    select_button.clone().connect_clicked(move |_| {
        if spinning.get() {
            return;
        }
        let buffer = items_view.buffer();
        let text = buffer
            .text(&buffer.start_iter(), &buffer.end_iter(), true)
            .to_string();
        let items = parse_items(&text);
        if items.is_empty() {
            append_log(
                &log_view,
                &format!("{PREFIX} Error: the item list is empty."),
            );
            status_label.set_text("Add at least one item.");
            return;
        }

        append_log(
            &log_view,
            &format!("{PREFIX} Drawing from {} item(s)", items.len()),
        );
        spinning.set(true);
        select_button.set_sensitive(false);
        result_label.set_text(" ");
        status_label.set_text("");

        let result_label = result_label.clone();
        let status_label = status_label.clone();
        let select_button = select_button.clone();
        let remove_check = remove_check.clone();
        let result_view = result_view.clone();
        let log_view = log_view.clone();
        let timeout_items_view = items_view.clone();
        let spinning = spinning.clone();
        let timeout_source = active_source.clone();
        let mut steps = SPIN_STEPS;
        let source_id =
            glib::timeout_add_local(Duration::from_millis(SPIN_INTERVAL_MS), move || {
                if !spinning.get() {
                    return glib::ControlFlow::Break;
                }
                if steps > 0 {
                    if let Some(candidate) = choose_item(&items) {
                        result_label.set_text(&candidate);
                    }
                    steps -= 1;
                    return glib::ControlFlow::Continue;
                }

                if let Some(choice) = choose_item(&items) {
                    result_label.set_text(&choice);
                    status_label.set_text(&format!("Selected from {} item(s).", items.len()));
                    append_log(&log_view, &format!("{PREFIX} Selected: {choice}"));
                    set_result(&result_view, &format!("# Random Item Select\n\n{choice}\n"));
                    if remove_check.is_active() {
                        let remaining = remaining_items(&items, &choice);
                        timeout_items_view.buffer().set_text(&remaining.join("\n"));
                    }
                } else {
                    append_log(
                        &log_view,
                        &format!("{PREFIX} Error: the item list is empty."),
                    );
                    status_label.set_text("Add at least one item.");
                }
                spinning.set(false);
                select_button.set_sensitive(true);
                timeout_source.borrow_mut().take();
                glib::ControlFlow::Break
            });
        *active_source.borrow_mut() = Some(source_id);
    });

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_trimmed_non_empty_items() {
        assert_eq!(
            parse_items("  one  \n\n two\r\n   \nthree"),
            vec!["one", "two", "three"]
        );
        assert!(parse_items(" \n\t\n").is_empty());
    }

    #[test]
    fn removing_the_choice_matches_python_and_removes_duplicates() {
        let items = vec![
            "shared".to_string(),
            "shared".to_string(),
            "other".to_string(),
        ];
        assert_eq!(remaining_items(&items, "shared"), vec!["other"]);
        assert_eq!(remaining_items(&items, "other"), vec!["shared", "shared"]);
    }

    #[test]
    fn random_choice_is_a_member_or_none() {
        let items = vec!["A".to_string(), "B".to_string(), "C".to_string()];
        let choice = choose_item(&items).expect("items should produce a choice");
        assert!(items.contains(&choice));
        assert_eq!(choose_item(&[]), None);
    }
}
