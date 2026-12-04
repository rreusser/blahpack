/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zgehd2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zgehd2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zgehd2( '10' ); // $ExpectError
	zgehd2( true ); // $ExpectError
	zgehd2( false ); // $ExpectError
	zgehd2( null ); // $ExpectError
	zgehd2( undefined ); // $ExpectError
	zgehd2( [] ); // $ExpectError
	zgehd2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zgehd2(); // $ExpectError
}
