/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dpttrf = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dpttrf( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dpttrf( '10' ); // $ExpectError
	dpttrf( true ); // $ExpectError
	dpttrf( false ); // $ExpectError
	dpttrf( null ); // $ExpectError
	dpttrf( undefined ); // $ExpectError
	dpttrf( [] ); // $ExpectError
	dpttrf( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dpttrf(); // $ExpectError
}
