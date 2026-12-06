# Derive optional version/git-suffix enrichment on top of project(libMBD VERSION ...).
# The base semantic version (PROJECT_VERSION_MAJOR/MINOR/PATCH) always comes from
# project(libMBD VERSION ...) in CMakeLists.txt so shallow clones, tarballs, and
# builds without Git always have a valid numeric version.

set(PROJECT_VERSION_SUFFIX "")

if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/cmake/libMBDVersionTag.cmake")
    include(libMBDVersionTag)
    if(VERSION_TAG MATCHES "^([0-9]+)\\.([0-9]+)\\.([0-9]+)-?(.*)$")
        set(PROJECT_VERSION "${VERSION_TAG}")
        set(PROJECT_VERSION_MAJOR "${CMAKE_MATCH_1}")
        set(PROJECT_VERSION_MINOR "${CMAKE_MATCH_2}")
        set(PROJECT_VERSION_PATCH "${CMAKE_MATCH_3}")
        set(PROJECT_VERSION_SUFFIX "${CMAKE_MATCH_4}")
    elseif(VERSION_TAG)
        set(PROJECT_VERSION_SUFFIX "${VERSION_TAG}")
    endif()
    message(STATUS "Setting version to ${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR}.${PROJECT_VERSION_PATCH} (suffix: '${PROJECT_VERSION_SUFFIX}') from libMBDVersionTag.cmake")
elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/.git")
    find_package(Git QUIET)
    if(Git_FOUND)
        execute_process(
            COMMAND ${GIT_EXECUTABLE} describe --tags --dirty=.dirty
            RESULT_VARIABLE _mbd_git_tag_rc
            OUTPUT_VARIABLE _mbd_git_desc
            WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
            ERROR_QUIET
            OUTPUT_STRIP_TRAILING_WHITESPACE)

        if(_mbd_git_tag_rc EQUAL 0 AND _mbd_git_desc MATCHES "^([0-9]+)\\.([0-9]+)\\.([0-9]+)-?(.*)$")
            set(PROJECT_VERSION "${_mbd_git_desc}")
            set(PROJECT_VERSION_MAJOR "${CMAKE_MATCH_1}")
            set(PROJECT_VERSION_MINOR "${CMAKE_MATCH_2}")
            set(PROJECT_VERSION_PATCH "${CMAKE_MATCH_3}")
            set(PROJECT_VERSION_SUFFIX "${CMAKE_MATCH_4}")
            message(STATUS "Setting version tag to ${_mbd_git_desc} from Git")
        else()
            # Shallow clone or untagged commit: keep numeric version from project(),
            # and record the short commit hash in PROJECT_VERSION_SUFFIX.
            execute_process(
                COMMAND ${GIT_EXECUTABLE} describe --always --dirty=.dirty
                RESULT_VARIABLE _mbd_git_hash_rc
                OUTPUT_VARIABLE _mbd_git_hash
                WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
                ERROR_QUIET
                OUTPUT_STRIP_TRAILING_WHITESPACE)
            if(_mbd_git_hash_rc EQUAL 0 AND _mbd_git_hash)
                set(PROJECT_VERSION_SUFFIX "${_mbd_git_hash}")
                set(PROJECT_VERSION "${PROJECT_VERSION_MAJOR}.${PROJECT_VERSION_MINOR}.${PROJECT_VERSION_PATCH}-${PROJECT_VERSION_SUFFIX}")
            endif()
            message(STATUS "Setting version to ${PROJECT_VERSION} (shallow/untagged Git checkout)")
        endif()
    else()
        message(STATUS "Git not found; using project version ${PROJECT_VERSION}")
    endif()
else()
    message(STATUS "Not in a Git repository; using project version ${PROJECT_VERSION}")
endif()
