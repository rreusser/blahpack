/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dpbsvx = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dpbsvx( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dpbsvx( 10 ); // $ExpectError
	dpbsvx( true ); // $ExpectError
	dpbsvx( false ); // $ExpectError
	dpbsvx( null ); // $ExpectError
	dpbsvx( undefined ); // $ExpectError
	dpbsvx( [] ); // $ExpectError
	dpbsvx( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dpbsvx(); // $ExpectError
}
