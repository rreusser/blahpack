/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasq3 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlasq3( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlasq3( '10' ); // $ExpectError
	dlasq3( true ); // $ExpectError
	dlasq3( false ); // $ExpectError
	dlasq3( null ); // $ExpectError
	dlasq3( undefined ); // $ExpectError
	dlasq3( [] ); // $ExpectError
	dlasq3( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlasq3(); // $ExpectError
}
