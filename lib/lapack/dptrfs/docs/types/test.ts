/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dptrfs = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dptrfs( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dptrfs( '10' ); // $ExpectError
	dptrfs( true ); // $ExpectError
	dptrfs( false ); // $ExpectError
	dptrfs( null ); // $ExpectError
	dptrfs( undefined ); // $ExpectError
	dptrfs( [] ); // $ExpectError
	dptrfs( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dptrfs(); // $ExpectError
}
