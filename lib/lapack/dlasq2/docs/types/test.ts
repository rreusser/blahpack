/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasq2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlasq2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlasq2( '10' ); // $ExpectError
	dlasq2( true ); // $ExpectError
	dlasq2( false ); // $ExpectError
	dlasq2( null ); // $ExpectError
	dlasq2( undefined ); // $ExpectError
	dlasq2( [] ); // $ExpectError
	dlasq2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlasq2(); // $ExpectError
}
