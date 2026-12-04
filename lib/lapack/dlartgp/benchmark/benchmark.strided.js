/**
* @license MIT
*
* Copyright (c) 2026 Ricky Reusser.
*
* Derived from the LAPACK 3.12.0 reference implementation (BSD-3-Clause).
* See LICENSE.txt in the repository root for the full license text and
* upstream attribution.
*/

// MODULES //

import bench from '@stdlib/bench/lib/index.js';
import pkgJson from './../package.json' with { type: 'json' };
import dlartgp from './../lib/strided.js';


// VARIABLES //

const pkg = pkgJson.name;



// MAIN //

/**
* Benchmark strided export.
*
* @private
* @param {Benchmark} b - benchmark instance
*/
function benchmark( b ) {
	const cs = new Float64Array( 1 );
	const sn = new Float64Array( 1 );
	const r = new Float64Array( 1 );
	let i;

	b.tic();
	for ( i = 0; i < b.iterations; i++ ) {
		dlartgp( ( i % 7 ) + 1.0, ( i % 5 ) + 1.0, cs, sn, r );
		if ( Number.isNaN( r[ 0 ] ) ) {
			b.fail( 'should not return NaN' );
		}
	}
	b.toc();
	if ( Number.isNaN( r[ 0 ] ) ) {
		b.fail( 'should not return NaN' );
	}
	b.pass( 'benchmark finished' );
	b.end();
}

bench( pkg + ':strided', benchmark );
