/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaruv = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlaruv( new Float64Array( 25 ) ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a Float64Array...
{
	dlaruv( '10' ); // $ExpectError
	dlaruv( 10 ); // $ExpectError
	dlaruv( true ); // $ExpectError
	dlaruv( false ); // $ExpectError
	dlaruv( null ); // $ExpectError
	dlaruv( undefined ); // $ExpectError
	dlaruv( [] ); // $ExpectError
	dlaruv( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaruv(); // $ExpectError
}
