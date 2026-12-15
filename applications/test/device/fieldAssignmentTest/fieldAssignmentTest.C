/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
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

Application
    fieldAssignmentTest

Description
    Check Field compound assignments with and without pool storage.

\*---------------------------------------------------------------------------*/

#include "OSspecific.H"
#include "argList.H"
#include "Field.H"
#include "fieldTypes.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class Type>
void testAssignments(const label size, const bool pooled)
{
    const poolSwitch usePool(pooled);
    Field<Type> values(List<Type>(size, usePool));
    List<Type> offsets(size, usePool);
    List<scalar> factors(size, usePool);

    if (values.usePool() != pooled || offsets.usePool() != pooled
     || factors.usePool() != pooled)
    {
        FatalErrorInFunction
            << "Unexpected storage for " << pTraits<Type>::typeName
            << ", pool " << pooled << exit(FatalError);
    }

    // Distinct components and small integers give exact results even in SP.
    Type unit(Zero);
    for (direction cmpt = 0; cmpt < pTraits<Type>::nComponents; ++cmpt)
    {
        setComponent(unit, cmpt) = cmpt + 1;
    }

    forAll(values, i)
    {
        values[i] = scalar(i + 1)*unit;
        offsets[i] = scalar(i + 2)*unit;
        factors[i] = (i % 2 ? 2 : 4);
    }

    const auto check = [&](const char* op, const auto& expected)
    {
        forAll(values, i)
        {
            const Type want = scalar(expected(i))*unit;
            if (values[i] != want)
            {
                FatalErrorInFunction
                    << pTraits<Type>::typeName << ' ' << op
                    << ", pool " << pooled << ", index " << i
                    << ", expected " << want << ", got " << values[i]
                    << exit(FatalError);
            }
        }
    };

    const auto original = [](label i) { return i + 1; };
    const auto twice = [](label i) { return 2*(i + 1); };

    values += unit;
    check("+= value", [](label i) { return i + 2; });
    values -= unit;
    check("-= value", original);
    values *= scalar(2);
    check("*= value", twice);
    values /= scalar(2);
    check("/= value", original);

    values += offsets;
    check("+= list", [](label i) { return 2*i + 3; });
    values -= offsets;
    check("-= list", original);
    values *= factors;
    check("*= list", [&](label i) { return (i + 1)*factors[i]; });
    values /= factors;
    check("/= list", original);

    auto delta = tmp<Field<Type>>::New(List<Type>(size, unit, usePool));
    values += delta;
    check("+= tmp", [](label i) { return i + 2; });
    if (delta.valid())
    {
        FatalErrorInFunction << "Temporary not cleared" << exit(FatalError);
    }

    values -= unit;
    const UList<Type>& self = values;
    values += self;
    check("+= self", twice);
    values -= self;
    check("-= self", [](label) { return 0; });
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote("Test Field compound assignments");

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "initDevice.H"
    #include "createMemoryPool.H"
    (void)memPool;

    for (const bool pooled : {false, true})
    {
        for (const label size : {0, 257})
        {
            #define testField(Type, ...) testAssignments<Type>(size, pooled);
            FOR_ALL_FIELD_TYPES(testField)
            #undef testField
        }
    }

    // A type outside FOR_ALL_FIELD_TYPES must still instantiate normally.
    Field<label> labels(List<label>(1, label(3), poolSwitch(true)));
    labels += label(2);
    if (labels[0] != 5)
    {
        FatalErrorInFunction << "Field<label> += failed" << exit(FatalError);
    }

    Info << "Field compound assignments passed" << endl;
    return 0;
}


// ************************************************************************* //
