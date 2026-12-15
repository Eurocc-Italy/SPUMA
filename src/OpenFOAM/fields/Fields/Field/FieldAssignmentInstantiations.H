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

\*---------------------------------------------------------------------------*/

// Included for both the extern declarations and the single set of definitions.
// Leave tmp forwarding overloads and user-defined types in the normal path.

#include "fieldTypes.H"

namespace Foam
{

#define instantiateFieldAssignments(Type, Prefix)                             \
    Prefix void Field<Type>::operator+=(const UList<Type>&);                  \
    Prefix void Field<Type>::operator-=(const UList<Type>&);                  \
    Prefix void Field<Type>::operator*=(const UList<scalar>&);                \
    Prefix void Field<Type>::operator/=(const UList<scalar>&);                \
    Prefix void Field<Type>::operator+=(const Type&);                         \
    Prefix void Field<Type>::operator-=(const Type&);                         \
    Prefix void Field<Type>::operator*=(const scalar&);                       \
    Prefix void Field<Type>::operator/=(const scalar&);

FOR_ALL_FIELD_TYPES(instantiateFieldAssignments, FOAM_FIELD_ASSIGNMENT_TEMPLATE)

#undef instantiateFieldAssignments

} // End namespace Foam

// ************************************************************************* //
