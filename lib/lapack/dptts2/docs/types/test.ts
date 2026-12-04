/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dptts2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dptts2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dptts2( '10' ); // $ExpectError
	dptts2( true ); // $ExpectError
	dptts2( false ); // $ExpectError
	dptts2( null ); // $ExpectError
	dptts2( undefined ); // $ExpectError
	dptts2( [] ); // $ExpectError
	dptts2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dptts2(); // $ExpectError
}
