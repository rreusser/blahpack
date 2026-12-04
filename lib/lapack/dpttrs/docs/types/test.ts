/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dpttrs = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dpttrs( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dpttrs( '10' ); // $ExpectError
	dpttrs( true ); // $ExpectError
	dpttrs( false ); // $ExpectError
	dpttrs( null ); // $ExpectError
	dpttrs( undefined ); // $ExpectError
	dpttrs( [] ); // $ExpectError
	dpttrs( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dpttrs(); // $ExpectError
}
