/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dsbgst = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dsbgst( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dsbgst( 10 ); // $ExpectError
	dsbgst( true ); // $ExpectError
	dsbgst( false ); // $ExpectError
	dsbgst( null ); // $ExpectError
	dsbgst( undefined ); // $ExpectError
	dsbgst( [] ); // $ExpectError
	dsbgst( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dsbgst(); // $ExpectError
}
