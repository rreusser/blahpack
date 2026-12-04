/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgetc2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dgetc2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dgetc2( '10' ); // $ExpectError
	dgetc2( true ); // $ExpectError
	dgetc2( false ); // $ExpectError
	dgetc2( null ); // $ExpectError
	dgetc2( undefined ); // $ExpectError
	dgetc2( [] ); // $ExpectError
	dgetc2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgetc2(); // $ExpectError
}
