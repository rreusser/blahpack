/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlagv2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlagv2( new Float64Array( 25 ) ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a Float64Array...
{
	dlagv2( '10' ); // $ExpectError
	dlagv2( 10 ); // $ExpectError
	dlagv2( true ); // $ExpectError
	dlagv2( false ); // $ExpectError
	dlagv2( null ); // $ExpectError
	dlagv2( undefined ); // $ExpectError
	dlagv2( [] ); // $ExpectError
	dlagv2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlagv2(); // $ExpectError
}
