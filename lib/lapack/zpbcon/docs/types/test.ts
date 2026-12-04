/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zpbcon = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zpbcon( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zpbcon( '10' ); // $ExpectError
	zpbcon( true ); // $ExpectError
	zpbcon( false ); // $ExpectError
	zpbcon( null ); // $ExpectError
	zpbcon( undefined ); // $ExpectError
	zpbcon( [] ); // $ExpectError
	zpbcon( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zpbcon(); // $ExpectError
}
