option(MML_WARNINGS_AS_ERRORS "Treat compiler warnings as errors in first-party targets" ON)
if(MSVC)
    # Virtual interface diamonds deliberately share one final overrider.
    add_compile_options(/W3 /wd4250)
    if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        # Interface defaults retain descriptive argument names even when unused.
        add_compile_options(/clang:-Wall /clang:-Wextra /clang:-Wno-unused-parameter)
    endif()
elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    # Match /W3: unused locals are diagnosed, named unused interface arguments are allowed.
    add_compile_options(-Wall -Wextra -Wno-unused-parameter)
endif()

if(MML_WARNINGS_AS_ERRORS)
    if(MSVC)
        add_compile_options(/WX)
    elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
        add_compile_options(-Werror)
    endif()
endif()
