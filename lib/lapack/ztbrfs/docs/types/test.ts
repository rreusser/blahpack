/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import ztbrfs = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	ztbrfs( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	ztbrfs( '10' ); // $ExpectError
	ztbrfs( true ); // $ExpectError
	ztbrfs( false ); // $ExpectError
	ztbrfs( null ); // $ExpectError
	ztbrfs( undefined ); // $ExpectError
	ztbrfs( [] ); // $ExpectError
	ztbrfs( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	ztbrfs(); // $ExpectError
}
