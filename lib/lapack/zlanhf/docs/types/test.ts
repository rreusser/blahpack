/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlanhf = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlanhf( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zlanhf( 10 ); // $ExpectError
	zlanhf( true ); // $ExpectError
	zlanhf( false ); // $ExpectError
	zlanhf( null ); // $ExpectError
	zlanhf( undefined ); // $ExpectError
	zlanhf( [] ); // $ExpectError
	zlanhf( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlanhf(); // $ExpectError
}
