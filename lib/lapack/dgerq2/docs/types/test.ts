/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgerq2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dgerq2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dgerq2( '10' ); // $ExpectError
	dgerq2( true ); // $ExpectError
	dgerq2( false ); // $ExpectError
	dgerq2( null ); // $ExpectError
	dgerq2( undefined ); // $ExpectError
	dgerq2( [] ); // $ExpectError
	dgerq2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgerq2(); // $ExpectError
}
