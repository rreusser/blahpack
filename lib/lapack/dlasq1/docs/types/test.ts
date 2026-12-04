/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlasq1 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlasq1( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlasq1( '10' ); // $ExpectError
	dlasq1( true ); // $ExpectError
	dlasq1( false ); // $ExpectError
	dlasq1( null ); // $ExpectError
	dlasq1( undefined ); // $ExpectError
	dlasq1( [] ); // $ExpectError
	dlasq1( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlasq1(); // $ExpectError
}
