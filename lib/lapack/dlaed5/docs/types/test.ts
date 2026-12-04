/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaed5 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlaed5( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlaed5( '10' ); // $ExpectError
	dlaed5( true ); // $ExpectError
	dlaed5( false ); // $ExpectError
	dlaed5( null ); // $ExpectError
	dlaed5( undefined ); // $ExpectError
	dlaed5( [] ); // $ExpectError
	dlaed5( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaed5(); // $ExpectError
}
