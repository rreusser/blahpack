/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zung2l = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zung2l( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zung2l( '10' ); // $ExpectError
	zung2l( true ); // $ExpectError
	zung2l( false ); // $ExpectError
	zung2l( null ); // $ExpectError
	zung2l( undefined ); // $ExpectError
	zung2l( [] ); // $ExpectError
	zung2l( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zung2l(); // $ExpectError
}
