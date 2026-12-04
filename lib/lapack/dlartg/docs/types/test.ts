/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlartg = require( './index' );


// TESTS //

// The function returns a void...
{
	dlartg( 10 ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlartg( '10' ); // $ExpectError
	dlartg( true ); // $ExpectError
	dlartg( false ); // $ExpectError
	dlartg( null ); // $ExpectError
	dlartg( undefined ); // $ExpectError
	dlartg( [] ); // $ExpectError
	dlartg( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlartg(); // $ExpectError
}
