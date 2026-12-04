/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dtrexc = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dtrexc( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dtrexc( 10 ); // $ExpectError
	dtrexc( true ); // $ExpectError
	dtrexc( false ); // $ExpectError
	dtrexc( null ); // $ExpectError
	dtrexc( undefined ); // $ExpectError
	dtrexc( [] ); // $ExpectError
	dtrexc( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dtrexc(); // $ExpectError
}
