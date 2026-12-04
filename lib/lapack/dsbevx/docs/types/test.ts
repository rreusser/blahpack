/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsbevx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dsbevx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dsbevx( 10 ); // $ExpectError
	dsbevx( true ); // $ExpectError
	dsbevx( false ); // $ExpectError
	dsbevx( null ); // $ExpectError
	dsbevx( undefined ); // $ExpectError
	dsbevx( [] ); // $ExpectError
	dsbevx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dsbevx(); // $ExpectError
}
