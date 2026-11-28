project(
    'model-task-1',
    'cpp',
    version: '0.1.0',
    default_options: [
        'cpp_std=c++26',
        'warning_level=3',
    ],
)

model_task1_includes= include_directories('include/model_task1')

grid_dep = dependency('grid', required: true)
thomas_dep = dependency('thomas', required: true)
program_options_dep = dependency(
    'boost',
    modules: ['program_options'],
    version: '>=1.92.0',
)

model_task1_dependencies = [grid_dep, thomas_dep]

model_task1_sources = files(
    'src/model_task1/calculus.cpp',
    'src/model_task1/solve.cpp',
    'src/model_task1/boundaries.cpp',
)
model_task1 = static_library(
    'model_task1',
    model_task1_sources,
    include_directories: model_task1_includes,
    dependencies: model_task1_dependencies,
)

model_task1_dep = declare_dependency(
    link_with: model_task1,
    include_directories: model_task1_includes,
    dependencies: model_task1_dependencies,
)

lab2_includes = include_directories('include/lab2')
lab2_sources = files(
    'src/lab2/variants.cpp',
    'src/lab2/analytic.cpp',
    'src/lab2/scheme.cpp',
    'src/lab2/report.cpp',
    'src/lab2/study.cpp',
)
# shared code of the four parts
lab2 = static_library(
    'lab2',
    lab2_sources,
    include_directories: lab2_includes,
    dependencies: model_task1_dep,
)

lab2_dep = declare_dependency(
    link_with: lab2,
    include_directories: lab2_includes,
    dependencies: model_task1_dep,
)

foreach part : ['part-1', 'part-2', 'part-3', 'part-4']
    executable(
        part,
        'src/' + part + '.cpp',
        dependencies: [lab2_dep, program_options_dep]
    )
endforeach
