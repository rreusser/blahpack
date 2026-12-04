/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtrcon = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dtrcon( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dtrcon( 10 ); // $ExpectError
	dtrcon( true ); // $ExpectError
	dtrcon( false ); // $ExpectError
	dtrcon( null ); // $ExpectError
	dtrcon( undefined ); // $ExpectError
	dtrcon( [] ); // $ExpectError
	dtrcon( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dtrcon(); // $ExpectError
}
