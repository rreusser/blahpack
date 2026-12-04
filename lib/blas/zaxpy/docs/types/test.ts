/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zaxpy = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zaxpy( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zaxpy( '10' ); // $ExpectError
	zaxpy( true ); // $ExpectError
	zaxpy( false ); // $ExpectError
	zaxpy( null ); // $ExpectError
	zaxpy( undefined ); // $ExpectError
	zaxpy( [] ); // $ExpectError
	zaxpy( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zaxpy(); // $ExpectError
}
