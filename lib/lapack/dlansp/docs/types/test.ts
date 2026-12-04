/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlansp = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlansp( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dlansp( 10 ); // $ExpectError
	dlansp( true ); // $ExpectError
	dlansp( false ); // $ExpectError
	dlansp( null ); // $ExpectError
	dlansp( undefined ); // $ExpectError
	dlansp( [] ); // $ExpectError
	dlansp( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlansp(); // $ExpectError
}
