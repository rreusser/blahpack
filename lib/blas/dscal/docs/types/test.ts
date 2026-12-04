/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dscal = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dscal( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	dscal( '10' ); // $ExpectError
	dscal( true ); // $ExpectError
	dscal( false ); // $ExpectError
	dscal( null ); // $ExpectError
	dscal( undefined ); // $ExpectError
	dscal( [] ); // $ExpectError
	dscal( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dscal(); // $ExpectError
}
