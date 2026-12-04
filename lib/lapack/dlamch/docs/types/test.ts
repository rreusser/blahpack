/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlamch = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlamch( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dlamch( 10 ); // $ExpectError
	dlamch( true ); // $ExpectError
	dlamch( false ); // $ExpectError
	dlamch( null ); // $ExpectError
	dlamch( undefined ); // $ExpectError
	dlamch( [] ); // $ExpectError
	dlamch( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlamch(); // $ExpectError
}
