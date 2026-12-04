/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import daxpy = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	daxpy( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	daxpy( '10' ); // $ExpectError
	daxpy( true ); // $ExpectError
	daxpy( false ); // $ExpectError
	daxpy( null ); // $ExpectError
	daxpy( undefined ); // $ExpectError
	daxpy( [] ); // $ExpectError
	daxpy( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	daxpy(); // $ExpectError
}
