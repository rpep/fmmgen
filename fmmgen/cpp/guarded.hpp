#pragma once
#include <cstring>
#include <exception>

//! Run f, turning an exception into a message and a non-zero result, for callers that are not C++.
template <typename F>
inline int guarded(char *error, size_t length, F f) {
  try {
    f();
    return 0;
  } catch (const std::exception &e) {
    std::strncpy(error, e.what(), length - 1);
  } catch (...) {
    std::strncpy(error, "unknown C++ exception", length - 1);
  }
  error[length - 1] = '\0';
  return 1;
}
