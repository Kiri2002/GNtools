pkgdatadir = get_option('prefix') / get_option('datadir') / meson.project_name()
gnome = import('gnome')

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
cargo_opt = [
  '--manifest-path', meson.project_source_root() / 'Cargo.toml',
  '--target-dir', meson.project_build_root() / 'src',
]
cargo_env = [
  'CARGO_HOME=' + meson.project_build_root() / 'cargo-home',
  'GNTOOLS_PKGDATADIR=' + pkgdatadir,
]

if get_option('buildtype') == 'release'
  cargo_opt += [ '--release' ]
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
    'env', cargo_env,
    cargo_bin, 'build',
    cargo_opt, '&&', 'cp',
    meson.project_build_root() / 'src' / rust_target / cargo_target,
    '@OUTPUT@',
  ]
)
