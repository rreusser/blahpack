// Benchmark: what does a complex division cost in each form (ticket 0143)?
//
// The question behind lib/cmplx.js's `divTo`: does routing every Fortran
// COMPLEX*16 division through one helper cost anything over an inline copy?
// It does not (V8 inlines the helper). Allocating forms (`cmplx.div`, stdlib's
// cdiv) cost about a hundred times as much, module-level result globals about
// three times, and the naive sum-of-squares form, the cheapest, is wrong once
// the divisor's modulus leaves [1e-154, 1e154].
//
// Methodology: 2^16 random divisions per pass, warm-up, then round-robin
// timing of every variant so drift affects all equally; median of 7 rounds.
//
// Usage: node bench/bench-complex-division.mjs

import cmplx from '../lib/cmplx.js';
import Complex128 from '@stdlib/complex/float64/ctor/lib/index.js';

const N = 1 << 16;
const X = new Float64Array( 4 * N );
for ( let i = 0; i < X.length; i++ ) {
	X[ i ] = ( Math.random() - 0.5 ) * Math.exp( 4 * ( Math.random() - 0.5 ) );
}
const Y = new Float64Array( 2 * N );
const OUT = new Float64Array( 2 );

// Module-level result globals (the pattern lib/cmplx.js replaced).
let QR = 0;
let QI = 0;
function divGlobals( ar, ai, br, bi ) {
	let r;
	let d;
	if ( Math.abs( bi ) <= Math.abs( br ) ) {
		r = bi / br;
		d = br + ( bi * r );
		QR = ( ar + ( ai * r ) ) / d;
		QI = ( ai - ( ar * r ) ) / d;
	} else {
		r = br / bi;
		d = bi + ( br * r );
		QR = ( ( ar * r ) + ai ) / d;
		QI = ( ( ai * r ) - ar ) / d;
	}
}

const variants = {
	'inline Smith': function inline() {
		let r;
		let d;
		for ( let k = 0; k < N; k++ ) {
			const ar = X[ 4 * k ];
			const ai = X[ ( 4 * k ) + 1 ];
			const br = X[ ( 4 * k ) + 2 ];
			const bi = X[ ( 4 * k ) + 3 ];
			if ( Math.abs( bi ) <= Math.abs( br ) ) {
				r = bi / br;
				d = br + ( bi * r );
				Y[ 2 * k ] = ( ar + ( ai * r ) ) / d;
				Y[ ( 2 * k ) + 1 ] = ( ai - ( ar * r ) ) / d;
			} else {
				r = br / bi;
				d = bi + ( br * r );
				Y[ 2 * k ] = ( ( ar * r ) + ai ) / d;
				Y[ ( 2 * k ) + 1 ] = ( ( ai * r ) - ar ) / d;
			}
		}
	},
	'cmplx.divTo singleton': function divTo() {
		for ( let k = 0; k < N; k++ ) {
			cmplx.divTo( OUT, 0, X[ 4 * k ], X[ ( 4 * k ) + 1 ], X[ ( 4 * k ) + 2 ], X[ ( 4 * k ) + 3 ] );
			Y[ 2 * k ] = OUT[ 0 ];
			Y[ ( 2 * k ) + 1 ] = OUT[ 1 ];
		}
	},
	'cmplx.divAt arrays': function divAt() {
		for ( let k = 0; k < N; k++ ) {
			cmplx.divAt( Y, 2 * k, X, 4 * k, X, ( 4 * k ) + 2 );
		}
	},
	'module globals': function globals() {
		for ( let k = 0; k < N; k++ ) {
			divGlobals( X[ 4 * k ], X[ ( 4 * k ) + 1 ], X[ ( 4 * k ) + 2 ], X[ ( 4 * k ) + 3 ] );
			Y[ 2 * k ] = QR;
			Y[ ( 2 * k ) + 1 ] = QI;
		}
	},
	'cmplx.div (allocates)': function alloc() {
		for ( let k = 0; k < N; k++ ) {
			const z = cmplx.div( new Complex128( X[ 4 * k ], X[ ( 4 * k ) + 1 ] ), new Complex128( X[ ( 4 * k ) + 2 ], X[ ( 4 * k ) + 3 ] ) );
			Y[ 2 * k ] = z.re;
			Y[ ( 2 * k ) + 1 ] = z.im;
		}
	},
	'naive (wrong at extremes)': function naive() {
		for ( let k = 0; k < N; k++ ) {
			const ar = X[ 4 * k ];
			const ai = X[ ( 4 * k ) + 1 ];
			const br = X[ ( 4 * k ) + 2 ];
			const bi = X[ ( 4 * k ) + 3 ];
			const den = ( br * br ) + ( bi * bi );
			Y[ 2 * k ] = ( ( ar * br ) + ( ai * bi ) ) / den;
			Y[ ( 2 * k ) + 1 ] = ( ( ai * br ) - ( ar * bi ) ) / den;
		}
	}
};

for ( const f of Object.values( variants ) ) {
	for ( let w = 0; w < 50; w++ ) {
		f();
	}
}
const res = {};
for ( let round = 0; round < 7; round++ ) {
	for ( const [ name, f ] of Object.entries( variants ) ) {
		const t0 = process.hrtime.bigint();
		for ( let rep = 0; rep < 40; rep++ ) {
			f();
		}
		( res[ name ] ??= [] ).push( Number( process.hrtime.bigint() - t0 ) / ( 40 * N ) );
	}
}
for ( const [ name, v ] of Object.entries( res ) ) {
	v.sort( ( a, b ) => a - b );
	console.log( name.padEnd( 28 ), 'median', v[ 3 ].toFixed( 2 ), 'ns/division' );
}
