/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zhbevx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zhbevx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	zhbevx( 10 ); // $ExpectError
	zhbevx( true ); // $ExpectError
	zhbevx( false ); // $ExpectError
	zhbevx( null ); // $ExpectError
	zhbevx( undefined ); // $ExpectError
	zhbevx( [] ); // $ExpectError
	zhbevx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zhbevx(); // $ExpectError
}
