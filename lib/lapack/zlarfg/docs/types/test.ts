/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlarfg = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlarfg( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zlarfg( '10' ); // $ExpectError
	zlarfg( true ); // $ExpectError
	zlarfg( false ); // $ExpectError
	zlarfg( null ); // $ExpectError
	zlarfg( undefined ); // $ExpectError
	zlarfg( [] ); // $ExpectError
	zlarfg( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlarfg(); // $ExpectError
}
