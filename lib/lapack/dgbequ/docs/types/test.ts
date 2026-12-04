/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgbequ = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dgbequ( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dgbequ( '10' ); // $ExpectError
	dgbequ( true ); // $ExpectError
	dgbequ( false ); // $ExpectError
	dgbequ( null ); // $ExpectError
	dgbequ( undefined ); // $ExpectError
	dgbequ( [] ); // $ExpectError
	dgbequ( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgbequ(); // $ExpectError
}
