/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlaexc = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dlaexc( true ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a boolean...
{
	dlaexc( '10' ); // $ExpectError
	dlaexc( 10 ); // $ExpectError
	dlaexc( null ); // $ExpectError
	dlaexc( undefined ); // $ExpectError
	dlaexc( [] ); // $ExpectError
	dlaexc( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlaexc(); // $ExpectError
}
