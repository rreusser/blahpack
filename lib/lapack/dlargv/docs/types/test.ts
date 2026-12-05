/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlargv = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlargv( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlargv( '10' ); // $ExpectError
	dlargv( true ); // $ExpectError
	dlargv( false ); // $ExpectError
	dlargv( null ); // $ExpectError
	dlargv( undefined ); // $ExpectError
	dlargv( [] ); // $ExpectError
	dlargv( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlargv(); // $ExpectError
}
