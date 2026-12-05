/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgtcon = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dgtcon( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dgtcon( 10 ); // $ExpectError
	dgtcon( true ); // $ExpectError
	dgtcon( false ); // $ExpectError
	dgtcon( null ); // $ExpectError
	dgtcon( undefined ); // $ExpectError
	dgtcon( [] ); // $ExpectError
	dgtcon( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgtcon(); // $ExpectError
}
