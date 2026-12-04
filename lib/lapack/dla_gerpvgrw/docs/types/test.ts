/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dla_gerpvgrw = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dla_gerpvgrw( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dla_gerpvgrw( '10' ); // $ExpectError
	dla_gerpvgrw( true ); // $ExpectError
	dla_gerpvgrw( false ); // $ExpectError
	dla_gerpvgrw( null ); // $ExpectError
	dla_gerpvgrw( undefined ); // $ExpectError
	dla_gerpvgrw( [] ); // $ExpectError
	dla_gerpvgrw( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dla_gerpvgrw(); // $ExpectError
}
