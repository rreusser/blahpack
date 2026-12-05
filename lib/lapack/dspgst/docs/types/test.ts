/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dspgst = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dspgst( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dspgst( '10' ); // $ExpectError
	dspgst( true ); // $ExpectError
	dspgst( false ); // $ExpectError
	dspgst( null ); // $ExpectError
	dspgst( undefined ); // $ExpectError
	dspgst( [] ); // $ExpectError
	dspgst( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dspgst(); // $ExpectError
}
