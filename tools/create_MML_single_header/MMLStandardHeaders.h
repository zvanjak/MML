/////////////////////////////////////////////////////////////////////////////////////
//  __ __ __ __ _                                                                  //
// |  |  |  |  | |    Minimal Math Library for Modern C++                          //
// | | | | | | | |__  version 2.1                                                  //
// |_| |_|_| |_|____| https://github.com/zvanjak/mml                               //
//                                                                                 //
// Copyright: 2023 - 2026, Zvonimir Vanjak                                         //
//                                                                                 //
// License: MIT License (see LICENSE.md)                                           //
//                                                                                 //
// This is a single-header version of MML - all headers combined into one file.    //
// For the multi-header version, see the mml/ directory.                           //
/////////////////////////////////////////////////////////////////////////////////////

#ifndef MML_SINGLE_HEADER
#define MML_SINGLE_HEADER

// Standard library headers
#include <stdexcept>
#include <initializer_list>
#include <memory>
#include <functional>
#include <type_traits>
#include <concepts>

#include <string>
#include <vector>
#include <array>
#include <list>
#include <tuple>
#include <utility>
#include <map>
#include <set>

#include <fstream>
#include <iostream>
#include <iomanip>
#include <sstream>
#include <filesystem>

#include <algorithm>
#include <numeric>
#include <cmath>
#include <cassert>
#include <limits>
#include <complex>
#include <numbers>
#include <optional>
#include <regex>
#include <cstdint>
#include <charconv>
#include <cctype>
#include <cerrno>
#include <climits>
#include <cstdlib>
#include <cstring>

#include <random>
#include <chrono>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <future>
#include <queue>
#include <stack>
#include <version>
// Apple Clang 17 (Xcode 16, macOS 15) has the <stop_token> header but not std::stop_token.
#ifdef __cpp_lib_jthread
#include <stop_token>
#endif


#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#else
#include <spawn.h>
#include <unistd.h>
#include <sys/wait.h>
#include <signal.h>
#ifdef __APPLE__
#include <crt_externs.h>
#endif
#endif
