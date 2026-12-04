/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zgtcon = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zgtcon( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zgtcon( 10 ); // $ExpectError
	zgtcon( true ); // $ExpectError
	zgtcon( false ); // $ExpectError
	zgtcon( null ); // $ExpectError
	zgtcon( undefined ); // $ExpectError
	zgtcon( [] ); // $ExpectError
	zgtcon( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zgtcon(); // $ExpectError
}
