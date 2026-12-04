/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import ztpcon = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	ztpcon( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	ztpcon( 10 ); // $ExpectError
	ztpcon( true ); // $ExpectError
	ztpcon( false ); // $ExpectError
	ztpcon( null ); // $ExpectError
	ztpcon( undefined ); // $ExpectError
	ztpcon( [] ); // $ExpectError
	ztpcon( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	ztpcon(); // $ExpectError
}
