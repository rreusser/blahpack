/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dlas2 = require( './index' );


// TESTS //

// The function returns a void...
{
	dlas2( 10 ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dlas2( '10' ); // $ExpectError
	dlas2( true ); // $ExpectError
	dlas2( false ); // $ExpectError
	dlas2( null ); // $ExpectError
	dlas2( undefined ); // $ExpectError
	dlas2( [] ); // $ExpectError
	dlas2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dlas2(); // $ExpectError
}
