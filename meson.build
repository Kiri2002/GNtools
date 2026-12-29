project('gntools', 'rust',
          version: '0.1.0',
          license: 'GPL-3.0-or-later',
    meson_version: '>= 1.0.0',
  default_options: [ 'warning_level=2', 'werror=false', ],
)

i18n = import('i18n')
gnome = import('gnome')

subdir('data')
subdir('src')
subdir('po')

install_data(
  'COPYING',
  install_dir: get_option('datadir') / 'licenses' / meson.project_name(),
)
install_data(
  'LICENSES/eggNOG-mapper-NOTICE.md',
  'LICENSES/eggNOG-mapper-LICENSE.txt',
  install_dir: get_option('datadir') / 'licenses' / 'eggNOG-mapper',
)

gnome.post_install(
     glib_compile_schemas: true,
    gtk_update_icon_cache: true,
  update_desktop_database: true,
)
