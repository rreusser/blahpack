/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlangb = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlangb( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dlangb( 10 ); // $ExpectError
	dlangb( true ); // $ExpectError
	dlangb( false ); // $ExpectError
	dlangb( null ); // $ExpectError
	dlangb( undefined ); // $ExpectError
	dlangb( [] ); // $ExpectError
	dlangb( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlangb(); // $ExpectError
}
