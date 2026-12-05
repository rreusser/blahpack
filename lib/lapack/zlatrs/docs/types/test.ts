/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zlatrs = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zlatrs( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zlatrs( '10' ); // $ExpectError
	zlatrs( true ); // $ExpectError
	zlatrs( false ); // $ExpectError
	zlatrs( null ); // $ExpectError
	zlatrs( undefined ); // $ExpectError
	zlatrs( [] ); // $ExpectError
	zlatrs( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zlatrs(); // $ExpectError
}
