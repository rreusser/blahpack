/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlanhb = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlanhb( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zlanhb( 10 ); // $ExpectError
	zlanhb( true ); // $ExpectError
	zlanhb( false ); // $ExpectError
	zlanhb( null ); // $ExpectError
	zlanhb( undefined ); // $ExpectError
	zlanhb( [] ); // $ExpectError
	zlanhb( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlanhb(); // $ExpectError
}
