pkgdatadir = get_option('prefix') / get_option('datadir') / meson.project_name()
gnome = import('gnome')
python = import('python')

exe_suffix = ''
if host_machine.system() == 'windows'
  exe_suffix = '.exe'
endif
cargo_target = meson.project_name() + exe_suffix

gnome.compile_resources('gntools',
  'gntools.gresource.xml',
  gresource_bundle: true,
  install: true,
  install_dir: pkgdatadir,
)

cargo_bin = find_program('cargo')
python_bin = python.find_installation('python3')

if get_option('buildtype') == 'release'
  rust_target = 'release'
else
  rust_target = 'debug'
endif

cargo_build = custom_target(
  'cargo-build',
  build_by_default: true,
  build_always_stale: true,
  output: cargo_target,
  console: true,
  install: true,
  install_dir: get_option('bindir'),
  command: [
    python_bin.full_path(),
    meson.project_source_root() / 'build-aux' / 'cargo-build.py',
    '--cargo', cargo_bin.full_path(),
    '--manifest-path', meson.project_source_root() / 'Cargo.toml',
    '--target-dir', meson.project_build_root() / 'src',
    '--target', cargo_target,
    '--profile', rust_target,
    '--cargo-home', meson.project_build_root() / 'cargo-home',
    '--pkgdatadir', pkgdatadir,
    '--output',
    '@OUTPUT@',
  ]
)
