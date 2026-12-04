/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dladiv = require( './index' );


// TESTS //

// The function returns a void...
{
	dladiv( 10 ); // $ExpectType void
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dladiv( '10' ); // $ExpectError
	dladiv( true ); // $ExpectError
	dladiv( false ); // $ExpectError
	dladiv( null ); // $ExpectError
	dladiv( undefined ); // $ExpectError
	dladiv( [] ); // $ExpectError
	dladiv( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dladiv(); // $ExpectError
}
