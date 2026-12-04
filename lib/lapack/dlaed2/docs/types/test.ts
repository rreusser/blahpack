/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaed2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlaed2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlaed2( '10' ); // $ExpectError
	dlaed2( true ); // $ExpectError
	dlaed2( false ); // $ExpectError
	dlaed2( null ); // $ExpectError
	dlaed2( undefined ); // $ExpectError
	dlaed2( [] ); // $ExpectError
	dlaed2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaed2(); // $ExpectError
}
