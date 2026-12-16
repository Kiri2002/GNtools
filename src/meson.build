pkgdatadir = get_option('prefix') / get_option('datadir') / meson.project_name()
moduledir = pkgdatadir / 'gntools'
gnome = import('gnome')

gnome.compile_resources('gntools',
  'gntools.gresource.xml',
  gresource_bundle: true,
  install: true,
  install_dir: pkgdatadir,
)

python = import('python')

conf = configuration_data()
conf.set('PYTHON', python.find_installation('python3').full_path())
conf.set('VERSION', meson.project_version())
conf.set('localedir', get_option('prefix') / get_option('localedir'))
conf.set('pkgdatadir', pkgdatadir)

configure_file(
  input: 'gntools.in',
  output: 'gntools',
  configuration: conf,
  install: true,
  install_dir: get_option('bindir'),
  install_mode: 'rwxr-xr-x'
)

gntools_sources = [
  '__init__.py',
  'main.py',
  'window.py',
  'app_info.py',
  'page_loader.py',
  'config.py',
  'menu_structure.py',
]

install_data(gntools_sources, install_dir: moduledir)
install_subdir('tools', install_dir: moduledir)
install_subdir('ui', install_dir: moduledir)
