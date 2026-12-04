/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zsprfs = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zsprfs( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zsprfs( '10' ); // $ExpectError
	zsprfs( true ); // $ExpectError
	zsprfs( false ); // $ExpectError
	zsprfs( null ); // $ExpectError
	zsprfs( undefined ); // $ExpectError
	zsprfs( [] ); // $ExpectError
	zsprfs( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zsprfs(); // $ExpectError
}
