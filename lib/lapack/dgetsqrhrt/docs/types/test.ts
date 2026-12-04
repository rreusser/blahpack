/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgetsqrhrt = require( './index' );


// TESTS //

// The function returns a number...
{
	dgetsqrhrt( 'column-major', 4, 3, 4, 2, 2, new Float64Array( 12 ), 4, new Float64Array( 6 ), 2, new Float64Array( 64 ) ); // $ExpectType number
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgetsqrhrt(); // $ExpectError
}

// The strided method returns a number...
{
	dgetsqrhrt.strided( 4, 3, 4, 2, 2, new Float64Array( 12 ), 1, 4, 0, new Float64Array( 6 ), 1, 2, 0, new Float64Array( 64 ), 1, 0 ); // $ExpectType number
}

// The compiler throws an error if the strided method is provided an unsupported number of arguments...
{
	dgetsqrhrt.strided(); // $ExpectError
}
