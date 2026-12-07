cmake_minimum_required(VERSION 3.16)
project(interleaving CXX)

set(CMAKE_CXX_STANDARD 17)
if (NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE "Release")
endif()

# grlina (Persistence-Algebra), installed with `sudo make install`.
find_package(grlina REQUIRED)

add_executable(interleave_decide interleave_decide.cpp)
target_link_libraries(interleave_decide PRIVATE grlina::grlina)

add_executable(check_map check_map.cpp)
target_link_libraries(check_map PRIVATE grlina::grlina)
