/*
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

import dgebak = require( './index' );


// TESTS //

// The function returns a Float64Array...
{
	dgebak( 'no-transpose' ); // $ExpectType Float64Array
}

// The compiler throws an error if the function is provided a first argument which is not a string...
{
	dgebak( 10 ); // $ExpectError
	dgebak( true ); // $ExpectError
	dgebak( false ); // $ExpectError
	dgebak( null ); // $ExpectError
	dgebak( undefined ); // $ExpectError
	dgebak( [] ); // $ExpectError
	dgebak( {} ); // $ExpectError
}

// The compiler throws an error if the function is provided an unsupported number of arguments...
{
	dgebak(); // $ExpectError
}
