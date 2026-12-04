/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlabad = require( './index' );


// TESTS //

// The function returns a void...
{
	dlabad( 10 ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlabad( '10' ); // $ExpectError
	dlabad( true ); // $ExpectError
	dlabad( false ); // $ExpectError
	dlabad( null ); // $ExpectError
	dlabad( undefined ); // $ExpectError
	dlabad( [] ); // $ExpectError
	dlabad( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlabad(); // $ExpectError
}
