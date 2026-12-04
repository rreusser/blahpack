/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dstebz = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dstebz( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dstebz( 10 ); // $ExpectError
	dstebz( true ); // $ExpectError
	dstebz( false ); // $ExpectError
	dstebz( null ); // $ExpectError
	dstebz( undefined ); // $ExpectError
	dstebz( [] ); // $ExpectError
	dstebz( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dstebz(); // $ExpectError
}
