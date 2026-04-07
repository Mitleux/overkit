# Copyright (c) 2020 Matthew J. Smith and Overkit contributors
# License: MIT (http://opensource.org/licenses/MIT)

# Location
OVERKIT_DIR = "E:/Users/ZIN/source/repos/overkit/install-root"

# Compiling/linking
OVERKIT_CPPFLAGS = -I"E:/Users/ZIN/source/repos/overkit/install-root/include"
OVERKIT_LDFLAGS = -L"E:/Users/ZIN/source/repos/overkit/install-root/lib"
OVERKIT_LIBS = -loverkit
OVERKIT_HEADERS = overkit.h

# Build option detection
OVERKIT_OPTION_SHARED_LIBS = 0
OVERKIT_OPTION_EXAMPLES = 0
OVERKIT_OPTION_TESTS = 0
OVERKIT_OPTION_COVERAGE = 0
OVERKIT_OPTION_PROFILE = 0
OVERKIT_OPTION_OPENMP = 0
OVERKIT_OPTION_HDF5 = 0
OVERKIT_OPTION_XPACC = 0
