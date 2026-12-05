/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlanhp = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlanhp( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zlanhp( 10 ); // $ExpectError
	zlanhp( true ); // $ExpectError
	zlanhp( false ); // $ExpectError
	zlanhp( null ); // $ExpectError
	zlanhp( undefined ); // $ExpectError
	zlanhp( [] ); // $ExpectError
	zlanhp( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlanhp(); // $ExpectError
}
