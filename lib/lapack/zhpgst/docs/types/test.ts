/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zhpgst = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zhpgst( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zhpgst( '10' ); // $ExpectError
	zhpgst( true ); // $ExpectError
	zhpgst( false ); // $ExpectError
	zhpgst( null ); // $ExpectError
	zhpgst( undefined ); // $ExpectError
	zhpgst( [] ); // $ExpectError
	zhpgst( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zhpgst(); // $ExpectError
}
