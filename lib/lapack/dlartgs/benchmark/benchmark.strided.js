/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

/* eslint-disable no-restricted-syntax */

// MODULES //

import bench from '@stdlib/bench/lib/index.js';
import pkgJson from './../package.json' with { type: 'json' };
import dlartgs from './../lib/strided.js';


// VARIABLES //

const pkg = pkgJson.name;


// FUNCTIONS //

/**
* Benchmark function.
*
* @private
* @param {Benchmark} b - benchmark instance
*/
function benchmark( b ) {
	const cs = new Float64Array( 1 );
	const sn = new Float64Array( 1 );
	let i;

	b.tic();
	for ( i = 0; i < b.iterations; i++ ) {
		dlartgs( 3.0 + ( i % 5 ), 4.0 + ( i % 7 ), 1.5, cs, sn );
		if ( Number.isNaN( cs[ 0 ] ) ) {
			b.fail( 'should not return NaN' );
		}
	}
	b.toc();
	if ( Number.isNaN( cs[ 0 ] ) ) {
		b.fail( 'should not return NaN' );
	}
	b.pass( 'benchmark finished' );
	b.end();
}


// MAIN //

bench( pkg + ':strided', benchmark );
