/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgesc2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dgesc2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dgesc2( '10' ); // $ExpectError
	dgesc2( true ); // $ExpectError
	dgesc2( false ); // $ExpectError
	dgesc2( null ); // $ExpectError
	dgesc2( undefined ); // $ExpectError
	dgesc2( [] ); // $ExpectError
	dgesc2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgesc2(); // $ExpectError
}
