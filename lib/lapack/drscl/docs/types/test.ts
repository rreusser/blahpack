/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import drscl = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	drscl( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	drscl( '10' ); // $ExpectError
	drscl( true ); // $ExpectError
	drscl( false ); // $ExpectError
	drscl( null ); // $ExpectError
	drscl( undefined ); // $ExpectError
	drscl( [] ); // $ExpectError
	drscl( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	drscl(); // $ExpectError
}
