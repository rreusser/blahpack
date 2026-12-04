/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zla_gerpvgrw = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zla_gerpvgrw( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zla_gerpvgrw( '10' ); // $ExpectError
	zla_gerpvgrw( true ); // $ExpectError
	zla_gerpvgrw( false ); // $ExpectError
	zla_gerpvgrw( null ); // $ExpectError
	zla_gerpvgrw( undefined ); // $ExpectError
	zla_gerpvgrw( [] ); // $ExpectError
	zla_gerpvgrw( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zla_gerpvgrw(); // $ExpectError
}
