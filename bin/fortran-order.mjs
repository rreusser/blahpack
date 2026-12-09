#!/usr/bin/env node

// Every Fortran statement whose evaluation order a translation can get wrong
// is reviewed against its JS (ticket 0161). bin/lib/fortran-order.mjs finds the
// candidates in the reference source of each module under lib/blas and
// lib/lapack (floating-point sums `X = X ± A ± B`, complex products that are
// not the first term of a sum, `A*X**k` and variable exponents);
// test/fortran-order.reviewed.json records, per routine and shape, each
// statement's verdict. A new translation, or a changed reference, brings
// statements with no verdict: read the JS for each and record it.
//
// Usage: node bin/fortran-order.mjs [--check] [--list] [routine ...]
//   --check   exit 1 if a candidate has no verdict or a verdict has no candidate
//   --list    print every candidate (default: only those with no verdict)
//   routine   limit to these routines (default: all)
//
// A verdict is a sentence: "ok: <how the JS evaluates it>" when the JS already
// matches gfortran's order, "fixed: <where>" when it was corrected. How to read
// a site, and the rules for each shape: docs/fortran-evaluation-order.md.

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath } from 'node:url';
import { candidates } from './lib/fortran-order.mjs';

const ROOT = path.resolve( path.dirname( fileURLToPath( import.meta.url ) ), '..' );
const REVIEWED = path.join( ROOT, 'test', 'fortran-order.reviewed.json' );
const SOURCES = [ 'BLAS/SRC', 'SRC', 'INSTALL' ];
const SHAPES = [ 'accumulate', 'complex-term', 'power' ];

const argv = process.argv.slice( 2 );
const CHECK = argv.includes( '--check' );
const LIST = argv.includes( '--list' );
const only = argv.filter( ( a ) => !a.startsWith( '--' ) );

function referenceDir() {
	const ref = JSON.parse( fs.readFileSync( path.join( ROOT, 'data', 'reference.json' ), 'utf8' ) );
	return path.join( ROOT, 'data', 'lapack-' + ref.lapack );
}

function sourceOf( dir, routine ) {
	for ( const sub of SOURCES ) {
		for ( const ext of [ '.f', '.f90' ] ) {
			const f = path.join( dir, sub, routine + ext );
			if ( fs.existsSync( f ) ) {
				return f;
			}
		}
	}
	return null;
}

const dir = referenceDir();
if ( !fs.existsSync( path.join( dir, 'SRC' ) ) ) {
	console.error( 'fortran-order: ' + path.relative( ROOT, dir ) + ' is missing; run bin/fetch-reference.sh' );
	process.exit( 1 );
}
const reviewed = JSON.parse( fs.readFileSync( REVIEWED, 'utf8' ) ).routines;
const found = {};
for ( const pkg of [ 'blas', 'lapack' ] ) {
	for ( const routine of fs.readdirSync( path.join( ROOT, 'lib', pkg ) ).sort() ) {
		if ( only.length && !only.includes( routine ) ) {
			continue;
		}
		const src = sourceOf( dir, routine );
		if ( !src ) {
			continue;
		}
		for ( const c of candidates( fs.readFileSync( src, 'utf8' ), src.endsWith( '.f90' ) ) ) {
			for ( const shape of c.shapes ) {
				found[ routine ] = found[ routine ] || {};
				found[ routine ][ shape ] = found[ routine ][ shape ] || {};
				( found[ routine ][ shape ][ c.stmt ] = found[ routine ][ shape ][ c.stmt ] || [] ).push( path.relative( ROOT, src ) + ':' + c.line );
			}
		}
	}
}

let missing = 0;
let stale = 0;
let total = 0;
for ( const routine of Object.keys( found ) ) {
	for ( const shape of SHAPES ) {
		for ( const stmt of Object.keys( ( found[ routine ][ shape ] ) || {} ) ) {
			total += 1;
			const verdict = ( ( reviewed[ routine ] || {} )[ shape ] || {} )[ stmt ];
			if ( typeof verdict !== 'string' || !/^(ok|fixed): \S/.test( verdict ) ) {
				missing += 1;
				console.log( 'NO VERDICT  ' + shape.padEnd( 12 ) + ' ' + found[ routine ][ shape ][ stmt ].join( ', ' ) + '  ' + stmt );
			} else if ( LIST ) {
				console.log( 'reviewed    ' + shape.padEnd( 12 ) + ' ' + found[ routine ][ shape ][ stmt ].join( ', ' ) + '  ' + stmt + '  -- ' + verdict );
			}
		}
	}
}
for ( const routine of Object.keys( reviewed ) ) {
	if ( only.length && !only.includes( routine ) ) {
		continue;
	}
	for ( const shape of Object.keys( reviewed[ routine ] ) ) {
		for ( const stmt of Object.keys( reviewed[ routine ][ shape ] ) ) {
			if ( !( ( found[ routine ] || {} )[ shape ] || {} )[ stmt ] ) {
				stale += 1;
				console.log( 'STALE       ' + shape.padEnd( 12 ) + ' ' + routine + '  ' + stmt + '  (no such candidate: remove the entry)' );
			}
		}
	}
}
console.log( '\n' + total + ' candidate statements in ' + Object.keys( found ).length + ' routines; ' + missing + ' without a verdict, ' + stale + ' stale verdicts' );
if ( CHECK && ( missing || stale ) ) {
	console.log( 'Record a verdict for each in test/fortran-order.reviewed.json after reading its JS (docs/fortran-evaluation-order.md, ticket 0161).' );
	process.exit( 1 );
}
