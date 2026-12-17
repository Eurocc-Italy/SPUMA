/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2016 OpenFOAM Foundation
    Copyright (C) 2016-2024 OpenCFD Ltd.
    Copyright (C) 2026 Cineca
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::SELLAddressing

Description
    To execute operations efficiently, SELL-C-sigma implements a structured 
    addressing layout:

    1) Local Padding: 
    Instead of padding every row to the global maximum row length 
    (like standard ELLPACK), SELL-C-sigma calculates the maximum row length 
    independently for each slice (of lenght C) and pads only up to that local maximum.

    2) Data Arrays:
    colsPtr_: stores the matching column indices mapped identically to the values array.   
    sliceBeginsPtr & slicesWidthPtr: auxiliary arrays that track the starting memory offset 
    and active width of each slice, allowing fast traversal during kernel execution.

SourceFiles
    SELLAddressing.C

\*---------------------------------------------------------------------------*/

#ifndef SELLAddressing_H
#define SELLAddressing_H

#include "labelList.H"
#include "Tuple2.H"
#include "lduAddressing.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                           Class SELLAddressing Declaration
\*---------------------------------------------------------------------------*/

class SELLAddressing
{
private:

    //- Private Data

        //- Number of equations/rows
        mutable label numRows_;

        //- Number of entries (after padding)
        mutable label numEntries_;

        //- Number of slices
        mutable label numSlices_;

    //- Demand-driven Private Data

        //- Map lower values into SELL values
        mutable labelList lowerToSELL_;

        //- Map upper values into SELL values
        mutable labelList upperToSELL_;

        //- Prefix-sum of elements per slice
        mutable labelList sliceBegins_;

        //- Padded width for each slice
        mutable labelList sliceWidths_;

        //- Packed SELL column indices, padded with INT32_MAX
        mutable labelList cols_;


    //- Private Member Functions

        //- Calculate all SELL addressing arrays from an lduAddressing
        void calcAddr(const lduAddressing& addr) const;


public:

    //- Static Data

        //- Vector length of each slice. It should be equal to the SIMD width
        // (or number of lanes) on CPUs or to the warp size (or wavefront)
        // on GPUs. Since optimal C can be different from this hardware value,
        // user can modify it by setting its value in the controlDict.
        static label C;


    // Generated Methods

        //- No copy construct
        SELLAddressing(const SELLAddressing&) = delete;

        //- No copy assignment
        void operator=(const SELLAddressing&) = delete;


    // Constructor

        //- Construct with number of equations/rows,
        // number of entries and lduAddressing
        SELLAddressing
        (
            const lduAddressing& addr
        );


    //- Destructor
    virtual ~SELLAddressing() = default;


    // Member Functions

    // Access

        //- Return number of equations/rows
        label numRows() const noexcept
        {
            return numRows_;
        }

        //- Return number of entries
        label numEntries() const noexcept
        {
            return numEntries_;
        }

        //- Return the number of slices
        label numSlices() const noexcept
        {
            return numSlices_;
        }

        //- Return column indices
        const labelUList& cols() const
        {
            return cols_;
        }

        //- Return lowerToSELL
        const labelUList& lowerToSELL() const
        {
            return lowerToSELL_;
        }

        //- Return upperToSELL
        const labelUList& upperToSELL() const
        {
            return upperToSELL_;
        }

        //- Return slicePtr
        const labelUList& sliceBegins() const
        {
            return sliceBegins_;
        }

        //- Return sliceWidthPtr
        const labelUList& sliceWidths() const
        {
            return sliceWidths_;
        }


    // Info

        //- Return info on the amount of padding
        void printInfo(const lduAddressing& addr) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// #ifdef NoRepository
// #endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
