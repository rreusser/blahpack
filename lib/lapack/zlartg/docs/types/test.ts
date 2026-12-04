/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlartg = require( './index' );


// TESTS //

// The function returns a void...
{
	zlartg( 10 ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zlartg( '10' ); // $ExpectError
	zlartg( true ); // $ExpectError
	zlartg( false ); // $ExpectError
	zlartg( null ); // $ExpectError
	zlartg( undefined ); // $ExpectError
	zlartg( [] ); // $ExpectError
	zlartg( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlartg(); // $ExpectError
}
