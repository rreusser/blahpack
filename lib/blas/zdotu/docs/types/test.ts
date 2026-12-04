/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import zdotu = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	zdotu( 10 ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a number...
{
	zdotu( '10' ); // $ExpectError
	zdotu( true ); // $ExpectError
	zdotu( false ); // $ExpectError
	zdotu( null ); // $ExpectError
	zdotu( undefined ); // $ExpectError
	zdotu( [] ); // $ExpectError
	zdotu( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	zdotu(); // $ExpectError
}
