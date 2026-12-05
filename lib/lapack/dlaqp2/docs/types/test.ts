/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaqp2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlaqp2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlaqp2( '10' ); // $ExpectError
	dlaqp2( true ); // $ExpectError
	dlaqp2( false ); // $ExpectError
	dlaqp2( null ); // $ExpectError
	dlaqp2( undefined ); // $ExpectError
	dlaqp2( [] ); // $ExpectError
	dlaqp2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaqp2(); // $ExpectError
}
