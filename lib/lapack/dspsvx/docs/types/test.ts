/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dspsvx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dspsvx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dspsvx( 10 ); // $ExpectError
	dspsvx( true ); // $ExpectError
	dspsvx( false ); // $ExpectError
	dspsvx( null ); // $ExpectError
	dspsvx( undefined ); // $ExpectError
	dspsvx( [] ); // $ExpectError
	dspsvx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dspsvx(); // $ExpectError
}
