/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasd5 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlasd5( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlasd5( '10' ); // $ExpectError
	dlasd5( true ); // $ExpectError
	dlasd5( false ); // $ExpectError
	dlasd5( null ); // $ExpectError
	dlasd5( undefined ); // $ExpectError
	dlasd5( [] ); // $ExpectError
	dlasd5( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlasd5(); // $ExpectError
}
