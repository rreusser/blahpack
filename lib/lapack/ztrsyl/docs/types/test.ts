/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.1 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import ztrsyl = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	ztrsyl( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	ztrsyl( 10 ); // $ExpectError
	ztrsyl( true ); // $ExpectError
	ztrsyl( false ); // $ExpectError
	ztrsyl( null ); // $ExpectError
	ztrsyl( undefined ); // $ExpectError
	ztrsyl( [] ); // $ExpectError
	ztrsyl( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	ztrsyl(); // $ExpectError
}
