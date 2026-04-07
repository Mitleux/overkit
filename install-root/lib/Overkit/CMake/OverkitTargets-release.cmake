#----------------------------------------------------------------
# Generated CMake target import file for configuration "Release".
#----------------------------------------------------------------

# Commands may need to know the format version.
set(CMAKE_IMPORT_FILE_VERSION 1)

# Import target "Overkit::overkit" for configuration "Release"
set_property(TARGET Overkit::overkit APPEND PROPERTY IMPORTED_CONFIGURATIONS RELEASE)
set_target_properties(Overkit::overkit PROPERTIES
  IMPORTED_LINK_INTERFACE_LANGUAGES_RELEASE "CXX"
  IMPORTED_LOCATION_RELEASE "${_IMPORT_PREFIX}/lib/liboverkit.a"
  )

list(APPEND _cmake_import_check_targets Overkit::overkit )
list(APPEND _cmake_import_check_files_for_Overkit::overkit "${_IMPORT_PREFIX}/lib/liboverkit.a" )

# Commands beyond this point should not need to know the version.
set(CMAKE_IMPORT_FILE_VERSION)
