/*---------------------------------------------------------------------------*\
  *      .  *_______ * ______ .  __ *  __ * ___ .___    .  ___ .   *  .     *
    *  .    /       | |   _  \  |  |  |  | |   \/   | *   /   \ *   .    *   .
 *    .  * .\   (---*.|  |_)  |.|  |  |  |*|  \  /  |. * /  *  \  .  *     *
 =^^=^^==^^^=\   \^=^=|   ___/=^|  |^=|  |=|  |\/|  |^^=/  /=\  \^=^=^^===^^^=
 0  o  O  o---)   \ 0 |  |   0  |  o--o  |o|  |  |  | o/  _____  \ 0   o  O
     0    |_______/   |__| o   o \______/  |__| 0|__| /__/  o  \__\   o
  O   o  o        0  o      0   O        o    o       O  o     0   o    0  o
-------------------------------------------------------------------------------
    Copyright (C) 2026 Cineca
-------------------------------------------------------------------------------
License
    This file is part of SPUMA.

    Notice:
    This is an integration of mixing plane code from the TurboWG project
    into SPUMA.
    The original licence notes are preserved.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\

License
    This file is part of the TurboWG project:
    https://sourceforge.net/projects/turbowg

    The files from the TurboWG project are free software: you can redistribute
    it and/or modify it under the terms of the GNU General Public License as
    published by the Free Software Foundation, either version 3 of the License,
    or (at your option) any later version.

    This source code is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with this source code.  If not, see <http://www.gnu.org/licenses/>.

    Special notice:
    This file is part of a port of the mixingPlane interface source code from
    the foam-extend project (https://sourceforge.net/projects/foam-extend/) to
    OpenFOAM (https://www.openfoam.com/). Most of the original source code has
    been preserved, including the comments and authorship/IP notices.

Contributors/Copyright:
    Martin Beaudoin, (2023)

\*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | foam-extend: Open Source CFD
   \\    /   O peration     | Version:     5.0
    \\  /    A nd           | Web:         http://www.foam-extend.org
     \\/     M anipulation  | For copyright notice see file Copyright
-------------------------------------------------------------------------------
License
    This file is part of foam-extend.

    foam-extend is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation, either version 3 of the License, or (at your
    option) any later version.

    foam-extend is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with foam-extend.  If not, see <http://www.gnu.org/licenses/>.

Description
    Mixing plane class dealing with transfer of data between two
    primitivePatches

Author
    Martin Beaudoin, Hydro-Quebec, 2009.  All rights reserved

Contributor
    Hrvoje Jasak, Wikki Ltd.

\*---------------------------------------------------------------------------*/

//#include "mixingPlaneInterpolationTemplate.H"
#include "demandDrivenData.H"
#include "primitivePatch.H"
#include "IOmanip.H"
#include "transform.H"
#include "RodriguesRotation.H"
#include "faceAreaWeightAMI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

// Compute master and slave patch addressing and weighting factors
//
//  Addressing:
//     Given the interpolation profile, find under which profile interval falls
//     any given  master and slave patch faces.
//
//  Weighting factors:
//     Find the amount of area intersection any given patch faces has with an
//     imaginary ribbon spanned from the profile interval that overlaps it.
//          Weighting factor == 1.0:  The face is completely overlapped
//           by its ribbon,
//          Weighting factor == 0.0:  The face is not overlapped by its ribbon.
//          GGI weighting factors are well suited for this.
//
//  For every interpolation profile intervals, we got:
//        'n' addresses and weighting factors for the master patch
//        'm' addresses and weighting factors for the slave patch
//

template<class MasterPatch, class SlavePatch>
void MixingPlaneInterpolation<MasterPatch, SlavePatch>::calcAddressing() const
{
    if
    (
       masterPatchToProfileAddrPtr_
    || masterProfileToPatchAddrPtr_
    || masterPatchToProfileWeightsPtr_
    || masterProfileToPatchWeightsPtr_
    || slavePatchToProfileAddrPtr_
    || slaveProfileToPatchAddrPtr_
    || slavePatchToProfileWeightsPtr_
    || slaveProfileToPatchWeightsPtr_
    )
    {
        FatalErrorIn
        (
            "void MixingPlaneInterpolation<MasterPatch, "
            "SlavePatch>::calcAddressing() const"
        )   << "Addressing already calculated"
            << abort(FatalError);
    }


    {
        // We need to make sure the normals for both the master-to-ribbon and shadow-to-ribbon AMI patches coupling
        // are each facing each other.
        // Since those patches are all defined in the transformed space defined by the chosen
        // coordinates system, those transformed patches are mostly flat patches, so we will only use the first
        // face of each patches to assess the direction of the patch normals.
        // We will compute the dot product of those two pairs of patch normals.
        // If the sign of the dot product is negative, then the surface normals of both patches are correctly aligned
        // for AMI.
        // If the sign of the dot product is positive, we will need to set the reverseTarget flag to true when
        // creating the AMI interpolator.
        //

        vector mixingPlanePatchNormal = this->mixingPlanePatch().faceNormals()[0];
        vector transformedMasterPatchNormal = mixingPlanePatchNormal;  // Temporary assignment
        vector transformedShadowPatchNormal = mixingPlanePatchNormal;  // Temporary assignment

        // When not running with empty mixingPlane patches (which will be the case for parallel runs for
        // all processors but one), grab the face normals from the first facet of the transformed patches.
        // Otherwise, the previous assignment will suffice for processors running with empty mixingPlane patches.
        if(this->transformedMasterPatch().size() > 0)
        {
            transformedMasterPatchNormal = this->transformedMasterPatch().faceNormals()[0];
        }

        if(this->transformedShadowPatch().size() > 0)
        {
            transformedShadowPatchNormal = this->transformedShadowPatch().faceNormals()[0];
        }

        bool masterToRibbonFlipNormal = sign(dot(mixingPlanePatchNormal, transformedMasterPatchNormal)) > 0;
        bool shadowToRibbonFlipNormal = sign(dot(mixingPlanePatchNormal, transformedShadowPatchNormal)) > 0;

        // Special case for the AMI running in parallel:
        // Since the ribbonPatch will be internally reassembled from all the processors instances when calling
        // the AMI interpolator, we need to create one full ribbonPatch on the processor where the complete
        // mixingPlane patches are located, and "empty" ribbonPatches on all other processors. This processor
        // is the only one that needs to evaluate the AMI weighting factors.
        //
        // NB: this implementation is based on the current requirement for the mixingPlane patches to be located on
        // a single processor when running in parallel. This will need to be revisited when a more general
        // parallelization of the mixingPlane will be implemented. MB, 08/2023

        bool mixP_assignedOnThisProc =
            this->transformedMasterPatch().size() > 0 &&
            this->transformedShadowPatch().size() > 0;

        const primitivePatch ribbonPatch
        (
            mixP_assignedOnThisProc ? Foam::SubList<face>(this->mixingPlanePatch()) : Foam::SubList<face>::null(),
            mixP_assignedOnThisProc ? this->mixingPlanePatch().points()             : Foam::Field<point>::null()
        );

        const primitivePatch masterPatch
        (
            Foam::SubList<face>(this->transformedMasterPatch()),
            this->transformedMasterPatch().points()
        );
        const primitivePatch shadowPatch
        (
            Foam::SubList<face>(this->transformedShadowPatch()),
            this->transformedShadowPatch().points()
        );

        // Do not require a match because of 360deg ribbons
        // But need to adjust the normals for the ribbon patch (reverseTarget)
        Foam::faceAreaWeightAMI wMasterToRibbon   (false,        masterToRibbonFlipNormal);
        Foam::faceAreaWeightAMI wShadowToRibbon   (false,        shadowToRibbonFlipNormal);
        wMasterToRibbon.upToDate(false);
        wShadowToRibbon.upToDate(false);
        // The ribbonPatch is the target weight for both configurations
        //            ::calculate( srcPatch,    tgtPatch)
        wMasterToRibbon.calculate( masterPatch, ribbonPatch );
        wShadowToRibbon.calculate( shadowPatch, ribbonPatch );

        // Need to normalise the weights because requireMatch was set to false.
        // With this trick, we get rid of the Warning from
        // Foam::advancingFrontAMI::checkPatches() because of dissimilar bounding
        // boxes
        wMasterToRibbon.normaliseWeights(true, true);
        wShadowToRibbon.normaliseWeights(true, true);

        masterPatchToProfileAddrPtr_ =
            new labelListList(wMasterToRibbon.tgtAddress());

        masterPatchToProfileWeightsPtr_ =
            new scalarListList(wMasterToRibbon.tgtWeights());

        slavePatchToProfileAddrPtr_ =
            new labelListList(wShadowToRibbon.tgtAddress());

        slavePatchToProfileWeightsPtr_ =
            new scalarListList(wShadowToRibbon.tgtWeights());


        // The transfer from profile to patch requires the slave weighting
        // factors so we can transfer the information back to the
        // slave patch using the standard GGI/AMI mechanism

        masterProfileToPatchAddrPtr_ =
            new labelListList(wMasterToRibbon.srcAddress());

        masterProfileToPatchWeightsPtr_ =
            new scalarListList(wMasterToRibbon.srcWeights());

        slaveProfileToPatchAddrPtr_ =
            new labelListList(wShadowToRibbon.srcAddress());

        slaveProfileToPatchWeightsPtr_ =
            new scalarListList(wShadowToRibbon.srcWeights());


        // indirect addressing
        masterPatchToProfileAddrListAddrPtr_ =
            new ListListAddr<labelList>(*masterPatchToProfileAddrPtr_);
        slavePatchToProfileAddrListAddrPtr_ =
            new ListListAddr<labelList>(*slavePatchToProfileAddrPtr_);
        masterPatchToProfileWeightsListAddrPtr_ =
            new ListListAddr<scalarList>(*masterPatchToProfileWeightsPtr_);
        slavePatchToProfileWeightsListAddrPtr_ =
            new ListListAddr<scalarList>(*slavePatchToProfileWeightsPtr_);

        masterProfileToPatchAddrListAddrPtr_ =
            new ListListAddr<labelList>(*masterProfileToPatchAddrPtr_);
        slaveProfileToPatchAddrListAddrPtr_ =
            new ListListAddr<labelList>(*slaveProfileToPatchAddrPtr_);
        masterProfileToPatchWeightsListAddrPtr_ =
            new ListListAddr<scalarList>(*masterProfileToPatchWeightsPtr_);
        slaveProfileToPatchWeightsListAddrPtr_ =
            new ListListAddr<scalarList>(*slaveProfileToPatchWeightsPtr_);
    }


    if (debug)
    {
        Info << "mixingPlane patch-to-patch weighting factors and addressing: " << endl;
        Info << "masterPatchToProfileAddr: "     << *masterPatchToProfileAddrPtr_ << endl;
        Info << "masterPatchToProfileWeights: "  << *masterPatchToProfileWeightsPtr_ << endl;
        Info << "slavePatchToProfileAddr: "      << *slavePatchToProfileAddrPtr_ << endl;
        Info << "slavePatchToProfileWeights: "   << *slavePatchToProfileWeightsPtr_ << endl;

        Info << "masterProfileToPatchAddr: "     << *masterProfileToPatchAddrPtr_ << endl;
        Info << "masterProfileToPatchWeights: "  << *masterProfileToPatchWeightsPtr_ << endl;
        Info << "slaveProfileToPatchAddr: "      << *slaveProfileToPatchAddrPtr_ << endl;
        Info << "slaveProfileToPatchWeights: "   << *slaveProfileToPatchWeightsPtr_ << endl;
    }
}


//  Generate Cartesian/Cylindrical tranformation tensor fields for
//  master and slave patches
template<class MasterPatch, class SlavePatch>
void
MixingPlaneInterpolation<MasterPatch, SlavePatch>::calcTransforms() const
{
    // Collapse in sweepAxis-wise direction
    const direction sweepDir = sweepAxisSwitch();

    // Master side
    masterPatchToProfileTPtr_ = new tensorField(masterPatch_.size());
    tensorField& mPatchToProfileT = *masterPatchToProfileTPtr_;

    masterProfileToPatchTPtr_ = new tensorField(masterPatch_.size());
    tensorField& mProfileToPatchT = *masterProfileToPatchTPtr_;

    if (cs().type() == coordSystem::cartesian::typeName)
    {
        // Identity tensor for cartesian space
        mPatchToProfileT = tensor(sphericalTensor::I);
        mProfileToPatchT = tensor(sphericalTensor::I);
    }
    else
    {
        // Get master patch face centers.
        // Warning: Face normals are not a good choice here. We need a vector
        // that will intersect the rotation axis. Furthermore, if the surface
        // normals are all parallel with the rotation axis, no valid rotation
        // tensors can be computed
        // Use face cell centers cause the fields are taken from cell centers
        vectorField globalMasterVectors
        (
            masterPatch_.faceCentres() - cs().origin()
        );

        // We need unit vectors for computing rotation tensor
        // We also need vectors lying into the plane normal to the rotation
        // axis. This is a major limitation of the current implementation of
        // rotationTensor() that is being used for computing rotation tensors:
        // we cannot specify the rotation axis. Instead, when using
        // rotationTensor(), the rotation axis will be aligned with the normal
        // of the plane spanned by the two vectors.
        // RodriguesRotation() was designed to overcome these limitations.

        // Move face vector into the local coordinate system
        vectorField localMasterVectors
        (
            cs().localVector(globalMasterVectors)
        );

        // Translate everything to theta=0
        localMasterVectors.replace(sweepDir, 0);

        // Transform back to global
        vectorField transformMasterVectors
        (
            cs().globalVector(localMasterVectors)
        );

        // Calculate transform tensors. These are pure rotation tensors,
        // aligned with the reference frame rotation axis
        mPatchToProfileT =
            RodriguesRotation
            (
                cs().e3(),
                globalMasterVectors,
                transformMasterVectors
            );

        mProfileToPatchT =
            RodriguesRotation
            (
                cs().e3(),
                transformMasterVectors,
                globalMasterVectors
            );
    }

    // Slave side

    slavePatchToProfileTPtr_ = new tensorField(slavePatch_.size());
    tensorField& sPatchToProfileT = *slavePatchToProfileTPtr_;

    slaveProfileToPatchTPtr_ = new tensorField(slavePatch_.size());
    tensorField& sProfileToPatchT = *slaveProfileToPatchTPtr_;

    if (cs().type() == coordSystem::cartesian::typeName)
    {
        // Identity tensor for cartesian space
        sPatchToProfileT = tensor(sphericalTensor::I);
        sProfileToPatchT = tensor(sphericalTensor::I);
    }
    else
    {
        // Get slave patch face centers.
        // Warning: Face normals are not a good choice here. We need a vector
        // that will intersect the rotation axis. Furthermore, if the surface
        // normals are all parallel with the rotation axis, no valid rotation
        // tensors can be computed
        vectorField globalSlaveVectors
        (
            slavePatch_.faceCentres() - cs().origin()
        );

        // We need unit vectors for computing rotation tensor
        // We also need vectors lying into the plane normal to the rotation
        // axis. This is a major limitation of the current implementation of
        // rotationTensor() that is being used for computing rotation tensors:
        // we cannot specify the rotation axis. Instead, when using
        // rotationTensor(), the rotation axis will be aligned with the normal
        // of the plane spanned by the two vectors.
        // RodriguesRotation() was designed to overcome these limitations.

        // Move face vector into the local coordinate system
        vectorField localSlaveVectors
        (
            cs().localVector(globalSlaveVectors)
        );

        // Translate everything to theta = 0
        localSlaveVectors.replace(sweepDir, 0);

        // Transform back to global
        vectorField transformSlaveVectors
        (
            cs().globalVector(localSlaveVectors)
        );

        // Calculate transform tensors. These are pure rotation tensors,
        // aligned with the reference frame rotation axis
        sPatchToProfileT =
            RodriguesRotation
            (
                cs().e3(),
                globalSlaveVectors,
                transformSlaveVectors
            );

        sProfileToPatchT =
            RodriguesRotation
            (
                cs().e3(),
                transformSlaveVectors,
                globalSlaveVectors
            );

        if (debug)
        {
            // We can remove this later when agree this is ok.
            const vectorField& slaveFaceCntr = slavePatch_.faceCentres();

            pointField transformedFaceCentre1
            (
                transform
                (
                    sPatchToProfileT,
                    slaveFaceCntr
                )
            );

            pointField transformedFaceCentre2
            (
                transform
                (
                    sProfileToPatchT,
                    transformedFaceCentre1
                )
            );

            InfoIn
            (
                "MixingPlaneInterpolation"
                "<SlavePatch, SlavePatch>::calcTransforms() const"
            )   << "slave face centre transformation check: "
                << "(should be zero!) mag = "
                << mag(transformedFaceCentre2 - slaveFaceCntr) << nl
                << " sum mag= "
                << sum(mag(transformedFaceCentre2 - slaveFaceCntr))
                << endl;
        }
    }
}


template<class MasterPatch, class SlavePatch>
void
MixingPlaneInterpolation<MasterPatch, SlavePatch>::clearAddressing()
{
    // Master side
    deleteDemandDrivenData(masterPatchToProfileAddrPtr_);
    deleteDemandDrivenData(masterProfileToPatchAddrPtr_);
    deleteDemandDrivenData(masterPatchToProfileWeightsPtr_);
    deleteDemandDrivenData(masterProfileToPatchWeightsPtr_);

    // Slave side
    deleteDemandDrivenData(slavePatchToProfileAddrPtr_);
    deleteDemandDrivenData(slaveProfileToPatchAddrPtr_);
    deleteDemandDrivenData(slavePatchToProfileWeightsPtr_);
    deleteDemandDrivenData(slaveProfileToPatchWeightsPtr_);

    // indirect addressing
    deleteDemandDrivenData(slavePatchToProfileAddrListAddrPtr_);
    deleteDemandDrivenData(slavePatchToProfileWeightsListAddrPtr_);
    deleteDemandDrivenData(masterPatchToProfileAddrListAddrPtr_);
    deleteDemandDrivenData(masterPatchToProfileWeightsListAddrPtr_);

    deleteDemandDrivenData(masterProfileToPatchAddrListAddrPtr_);
    deleteDemandDrivenData(masterProfileToPatchWeightsListAddrPtr_);
    deleteDemandDrivenData(slaveProfileToPatchAddrListAddrPtr_);
    deleteDemandDrivenData(slaveProfileToPatchWeightsListAddrPtr_);
}


template<class MasterPatch, class SlavePatch>
void
MixingPlaneInterpolation<MasterPatch, SlavePatch>::clearTransforms()
{
    // Master side
    deleteDemandDrivenData(masterPatchToProfileTPtr_);
    deleteDemandDrivenData(masterProfileToPatchTPtr_);

    // Slave side
    deleteDemandDrivenData(slavePatchToProfileTPtr_);
    deleteDemandDrivenData(slaveProfileToPatchTPtr_);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// ************************************************************************* //
