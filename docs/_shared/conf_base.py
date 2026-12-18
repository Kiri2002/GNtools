"""Values shared by the user and developer Sphinx projects."""

VERSION = "0.1.0"
AUTHOR = "Kiri, William Goodspeed"
COPYRIGHT = "2026, Kiri, William Goodspeed"
PROJECT_URL = "https://github.com/Kiri2002/GNtools"


def apply_common(globals_dict):
    """Apply the settings every GNtools Sphinx project shares."""
    globals_dict.update(
        {
            "copyright": COPYRIGHT,
            "author": AUTHOR,
            "version": VERSION,
            "release": VERSION,
            "extensions": [],
            "templates_path": [],
            "exclude_patterns": ["_build", "**/__pycache__", "Thumbs.db"],
            "pygments_style": "sphinx",
            "html_theme": "alabaster",
            "html_static_path": [],
            "html_last_updated_fmt": "%Y-%m-%d",
        }
    )
