/*---------------------------------------------------------------------------*\
  *      .  *_______ * ______ .  __ *  __ * ___ .___    .  ___ .   *  .     *
    *  .    /       | |   _  \  |  |  |  | |   \/   | *   /   \ *   .    *   .
 *    .  * .\   (---*.|  |_)  |.|  |  |  |*|  \  /  |. * /  *  \  .  *     *
 =^^=^^==^^^=\   \^=^=|   ___/=^|  |^=|  |=|  |\/|  |^^=/  /=\  \^=^=^^===^^^=
 0  o  O  o---)   \ 0 |  |   0  |  o--o  |o|  |  |  | o/  _____  \ 0   o  O
     0    |_______/   |__| o   o \______/  |__| 0|__| /__/  o  \__\   o
  O   o  o        0  o      0   O        o    o       O  o     0   o    0  o
-------------------------------------------------------------------------------
    Copyright (C) 2025 Cineca
-------------------------------------------------------------------------------
License
    This file is part of SPUMA.

    SPUMA is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    SPUMA is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with SPUMA.  If not, see <http://www.gnu.org/licenses/>.

Description
    Compile-time selection of the abort function to use inside Lambda functions.

SourceFiles
    deviceErrors.H

\*---------------------------------------------------------------------------*/
#include "error.H"
#include <cassert>

#ifndef Foam_device_errors_H
#define Foam_device_errors_H

#ifdef have_sycl

#include <sycl/sycl.hpp>

// AdaptiveCpp's generic (SSCP) target does not lower printf for PTX: a printf
// reachable from a kernel stays an unresolved extern and the CUDA JIT rejects
// the whole kernel. Its own device print builtin takes no format arguments
// and cannot be linked by the host (OpenMP) JIT. assert() works on every
// SSCP target, so on the device the message travels in the assertion text;
// host code keeps the formatted message.
#define fatalErrorInKernelFunction(msg, ...)                                  \
        __acpp_if_target_host                                                 \
        (                                                                     \
            printf("\nError in kernel function: \n" msg "\n", ##__VA_ARGS__); \
        )                                                                     \
        assert(!"Error in kernel function: " msg);

#define warningInKernelFunction(msg, ...)                                       \
        __acpp_if_target_host                                                   \
        (                                                                       \
            printf("\nWarning in kernel function: \n" msg "\n", ##__VA_ARGS__); \
        )

#else

#define fatalErrorInKernelFunction(msg, ...)                               \
        printf("\nError in kernel function: \n" msg "\n", ##__VA_ARGS__);  \
        assert(0);

#define warningInKernelFunction(msg, ...)                                    \
        printf("\nWarning in kernel function: \n" msg "\n", ##__VA_ARGS__);  \

#endif

#endif
