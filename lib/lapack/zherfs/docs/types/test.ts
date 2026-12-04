/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zherfs = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zherfs( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zherfs( '10' ); // $ExpectError
	zherfs( true ); // $ExpectError
	zherfs( false ); // $ExpectError
	zherfs( null ); // $ExpectError
	zherfs( undefined ); // $ExpectError
	zherfs( [] ); // $ExpectError
	zherfs( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zherfs(); // $ExpectError
}
