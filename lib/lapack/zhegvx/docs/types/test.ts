/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zhegvx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zhegvx( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zhegvx( '10' ); // $ExpectError
	zhegvx( true ); // $ExpectError
	zhegvx( false ); // $ExpectError
	zhegvx( null ); // $ExpectError
	zhegvx( undefined ); // $ExpectError
	zhegvx( [] ); // $ExpectError
	zhegvx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zhegvx(); // $ExpectError
}
