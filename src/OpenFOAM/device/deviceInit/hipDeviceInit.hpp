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

Class
    Foam::hipDeviceInit

Description
    Hip (AMD ROCm) device initialization backend

SourceFiles
    hipDeviceInit.hpp

\*---------------------------------------------------------------------------*/

#ifndef Foam_hip_deviceInit_H
#define Foam_hip_deviceInit_H

#include "deviceInit.H"
#include "label.H"
#include <hip/hip_runtime.h>
#include "hipError.hpp"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Class hipDeviceInit Declaration
\*---------------------------------------------------------------------------*/

class hipDeviceInit
: public deviceInit<hipDeviceInit>
{
    static int devID_;

    // percentage of max shared memory per block usable
    static double sharedMemoryPerBlockPercentage_;

    // number of threads per block
    static int nThreadsPerBlock_;

    // hip property struct
    static hipDeviceProp_t prop_;

public:

    static void _backendShutdown() {}

    static void _backendInit();

    static void setSharedMemoryPercentage
    (
        const scalar percentage
    )
    {
        sharedMemoryPerBlockPercentage_ = percentage;
    };

    static int getSharedMemoryPerBlock()
    {
        // note use a percentage of max allowable dynamic shared memory
        // because driver always reserve some of the total shared memory for static allocated object
        return prop_.sharedMemPerBlockOptin * sharedMemoryPerBlockPercentage_;
    }

    static int getNumberOfStreamingMultiprocessors()
    {
        return prop_.multiProcessorCount;
    }

    static void _setNumberOfThreadsPerBlock
    (
        const int nThreadsPerBlock
    );

    static int _getNumberOfThreadsPerBlock()
    {
        return nThreadsPerBlock_;
    }

    // add API to get the warp size of the device given that for gfx10 and above
    // the warp size decreased from 64 to 32 and ROCm does not assume it to be a compile time
    // constant on the host, we need to query it at runtime instead.
    static int getWarpSize()
    {
        return prop_.warpSize;
    }
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
