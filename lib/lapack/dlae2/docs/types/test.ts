/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlae2 = require( './index' );


// TESTS //

// The function returns a void...
{
	dlae2( 10 ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlae2( '10' ); // $ExpectError
	dlae2( true ); // $ExpectError
	dlae2( false ); // $ExpectError
	dlae2( null ); // $ExpectError
	dlae2( undefined ); // $ExpectError
	dlae2( [] ); // $ExpectError
	dlae2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlae2(); // $ExpectError
}
