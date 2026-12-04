/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import ztfsm = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	ztfsm( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	ztfsm( 10 ); // $ExpectError
	ztfsm( true ); // $ExpectError
	ztfsm( false ); // $ExpectError
	ztfsm( null ); // $ExpectError
	ztfsm( undefined ); // $ExpectError
	ztfsm( [] ); // $ExpectError
	ztfsm( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	ztfsm(); // $ExpectError
}
