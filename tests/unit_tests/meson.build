
gtest = dependency('gtest_main')
gmock = dependency('gmock')
if not gtest.found()
    subdir_done()
endif

tests_file_names_without_extension = [ 'DLList_test']


foreach name:  tests_file_names_without_extension
test(
    name,
    executable(
        name,
        files(name+'.cpp'),
        include_directories: incdir,
        link_with: corticalsim_lib,
        dependencies: [
            gtest,
            gmock,
            corticalsim_deps,
        ],
        cpp_args : ['-DUNIT_TEST_CONF_PATH="@0@"'.format(meson.project_source_root()+'/config/parameters_ARRAY.txt')],
    ),
    suite: 'unit',
)
endforeach
