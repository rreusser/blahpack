/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the BLAS 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import Complex128 = require( '@stdlib/complex/float64/ctor' );
import dcabs1 = require( './index' );


// TESTS //

// The function returns a number...
{
	dcabs1( new Complex128( 3.0, 4.0 ) ); // $ExpectType number
}

// The compiler throws an error if the function is provided a first argument which is not a complex number...
{
	dcabs1( 10 ); // $ExpectError
	dcabs1( '10' ); // $ExpectError
	dcabs1( true ); // $ExpectError
	dcabs1( false ); // $ExpectError
	dcabs1( null ); // $ExpectError
	dcabs1( undefined ); // $ExpectError
	dcabs1( [] ); // $ExpectError
	dcabs1( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dcabs1(); // $ExpectError
}
