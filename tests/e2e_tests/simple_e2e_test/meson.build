copy_data_files = custom_target(
    'copy_data_files',
    command: [
        python3,
        meson.project_source_root() / 'scripts/copy_dir.py',
        meson.current_source_dir() / 'data',
        meson.project_build_root() / 'data',
    ],
    capture: true,
    output: ['data_copy.log'],
)

corticalsim_simple_e2e_test_exec = executable(
    'corticalsim_simple_e2e_test_exec',
 files( 'main.cpp',),
    include_directories: incdir,
    link_with: corticalsim_lib,
    dependencies: [
        corticalsim_deps,
    ],
    cpp_args : ['-DSIMPLE_E2E_TEST_CONF_PATH="@0@"'.format(meson.current_source_dir()+'/config/parameters_ARRAY.txt')],
)

corticalsim_simple_e2e_test_runner = custom_target( 'corticalsim_simple_e2e_test_runner',
    command: [corticalsim_simple_e2e_test_exec],
    output: 'data',
    depends: [copy_data_files],
)

test('corticalsim_simple_e2e_test',
python3,
    args:[ meson.project_source_root() / 'scripts/diff_files.py',
        meson.project_build_root()+'/data/LRP/outputData', meson.current_source_dir()+'/golden_output/LRP/output_data'],
    depends: [corticalsim_simple_e2e_test_runner],
    suite: 'e2e',
    )

