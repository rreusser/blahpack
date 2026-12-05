/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgeequ = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dgeequ( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dgeequ( '10' ); // $ExpectError
	dgeequ( true ); // $ExpectError
	dgeequ( false ); // $ExpectError
	dgeequ( null ); // $ExpectError
	dgeequ( undefined ); // $ExpectError
	dgeequ( [] ); // $ExpectError
	dgeequ( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgeequ(); // $ExpectError
}
