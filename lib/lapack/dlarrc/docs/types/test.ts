/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlarrc = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlarrc( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dlarrc( 10 ); // $ExpectError
	dlarrc( true ); // $ExpectError
	dlarrc( false ); // $ExpectError
	dlarrc( null ); // $ExpectError
	dlarrc( undefined ); // $ExpectError
	dlarrc( [] ); // $ExpectError
	dlarrc( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlarrc(); // $ExpectError
}
