/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlapmr = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlapmr( true ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a boolean...
{
	dlapmr( '10' ); // $ExpectError
	dlapmr( 10 ); // $ExpectError
	dlapmr( null ); // $ExpectError
	dlapmr( undefined ); // $ExpectError
	dlapmr( [] ); // $ExpectError
	dlapmr( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlapmr(); // $ExpectError
}
