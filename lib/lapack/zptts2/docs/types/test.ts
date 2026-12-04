/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zptts2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zptts2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zptts2( '10' ); // $ExpectError
	zptts2( true ); // $ExpectError
	zptts2( false ); // $ExpectError
	zptts2( null ); // $ExpectError
	zptts2( undefined ); // $ExpectError
	zptts2( [] ); // $ExpectError
	zptts2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zptts2(); // $ExpectError
}
