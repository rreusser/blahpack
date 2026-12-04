/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dzsum1 = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dzsum1( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dzsum1( '10' ); // $ExpectError
	dzsum1( true ); // $ExpectError
	dzsum1( false ); // $ExpectError
	dzsum1( null ); // $ExpectError
	dzsum1( undefined ); // $ExpectError
	dzsum1( [] ); // $ExpectError
	dzsum1( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dzsum1(); // $ExpectError
}
