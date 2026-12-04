/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlags2 = require( './index' );


// TESTS //

// The function returns a void...
{
	dlags2( true ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a boolean...
{
	dlags2( '10' ); // $ExpectError
	dlags2( 10 ); // $ExpectError
	dlags2( null ); // $ExpectError
	dlags2( undefined ); // $ExpectError
	dlags2( [] ); // $ExpectError
	dlags2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlags2(); // $ExpectError
}
