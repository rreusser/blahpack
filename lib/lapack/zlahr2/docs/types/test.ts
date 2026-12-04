/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlahr2 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlahr2( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zlahr2( '10' ); // $ExpectError
	zlahr2( true ); // $ExpectError
	zlahr2( false ); // $ExpectError
	zlahr2( null ); // $ExpectError
	zlahr2( undefined ); // $ExpectError
	zlahr2( [] ); // $ExpectError
	zlahr2( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlahr2(); // $ExpectError
}
