/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dpftrs = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dpftrs( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dpftrs( 10 ); // $ExpectError
	dpftrs( true ); // $ExpectError
	dpftrs( false ); // $ExpectError
	dpftrs( null ); // $ExpectError
	dpftrs( undefined ); // $ExpectError
	dpftrs( [] ); // $ExpectError
	dpftrs( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dpftrs(); // $ExpectError
}
