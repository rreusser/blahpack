#!/usr/bin/env node

// Keep each module's per-case JSON fixtures (lib/<pkg>/<routine>/test/fixtures/*.json)
// in step with the Fortran fixture they were split from (test/fixtures/<routine>.jsonl).
//
// A JSONL line whose sanitized "name" matches an existing JSON file refreshes its numbers;
// the file keeps its layout (indented, as the original split wrote, or one compact line).
// An aggregate file (an array of named cases, one per line, such as battery.json) has each case
// refreshed the same way (ticket 0166).
// Only existing JSON files are touched: a module keeps the cases it chose, and a
// hand-written JSON file with no JSONL counterpart is left alone (ticket 0121).
//
// Usage: node bin/sync-fixtures.mjs [--check] [--jsonl-dir <dir>] [module-path ...]
//   --check      write nothing; list the files that differ and exit 1 if any do
//   --jsonl-dir  read <routine>.jsonl from <dir> (default test/fixtures)
//   With no module path, every module under lib/ is synced.

import fs from 'node:fs';
import { merge } from './lib/fixture-merge.mjs';
import path from 'node:path';

const argv = process.argv.slice( 2 );
const CHECK = argv.includes( '--check' );
let jsonlDir = 'test/fixtures';
const targets = [];
for ( let i = 0; i < argv.length; i++ ) {
	if ( argv[ i ] === '--jsonl-dir' ) {
		jsonlDir = argv[ ++i ];
	} else if ( !argv[ i ].startsWith( '--' ) ) {
		targets.push( argv[ i ].replace( /\/$/, '' ) );
	}
}

function sanitize( name ) {
	return name.replace( /[^a-zA-Z0-9_-]/g, '_' ).toLowerCase();
}

// JSON.stringify writes -0 as 0; the signed-zero cases need the sign (JSON.parse keeps it).
const NEG_ZERO = '\u0000-0\u0000';

function serialize( data, like ) {
	// Keep the file's own layout: indented (as the original split wrote) or one compact line, with or without a final newline.
	const indent = ( like.trimEnd().includes( '\n' ) ) ? '  ' : void 0;
	const s = JSON.stringify( data, ( k, v ) => ( Object.is( v, -0 ) ? NEG_ZERO : v ), indent );
	return s.split( JSON.stringify( NEG_ZERO ) ).join( '-0' ) + ( ( like.endsWith( '\n' ) ) ? '\n' : '' );
}

function sameBits( a, b ) {
	// Deep equality that tells -0 from 0 and NaN from NaN.
	if ( typeof a === 'number' || typeof b === 'number' ) {
		return Object.is( a, b );
	}
	if ( a === null || b === null || typeof a !== 'object' || typeof b !== 'object' ) {
		return a === b;
	}
	const ka = Object.keys( a );
	const kb = Object.keys( b );
	return ka.length === kb.length && ka.every( ( k ) => Object.prototype.hasOwnProperty.call( b, k ) && sameBits( a[ k ], b[ k ] ) );
}

function modules() {
	const out = [];
	for ( const pkg of fs.readdirSync( 'lib' ) ) {
		const dir = path.join( 'lib', pkg );
		if ( !fs.statSync( dir ).isDirectory() ) {
			continue;
		}
		for ( const r of fs.readdirSync( dir ) ) {
			out.push( path.join( dir, r ) );
		}
	}
	return out;
}

let changed = 0;
let files = 0;
for ( const mod of ( targets.length ? targets : modules() ) ) {
	const fixDir = path.join( mod, 'test', 'fixtures' );
	const jsonl = path.join( jsonlDir, path.basename( mod ) + '.jsonl' );
	if ( !fs.existsSync( fixDir ) || !fs.existsSync( jsonl ) ) {
		continue;
	}
	const cases = new Map();
	for ( const line of fs.readFileSync( jsonl, 'utf8' ).split( '\n' ) ) {
		if ( !line.trim() ) {
			continue;
		}
		let data;
		try {
			data = JSON.parse( line );
		} catch ( err ) {
			// NaN and Infinity are not JSON: such cases were never split; the test writes them out.
			console.error( jsonl + ': skipped a line that is not JSON' );
			continue;
		}
		if ( data.name !== void 0 ) {
			cases.set( sanitize( String( data.name ) ), data );
		}
	}
	for ( const f of fs.readdirSync( fixDir ) ) {
		if ( !f.endsWith( '.json' ) ) {
			continue;
		}
		const p = path.join( fixDir, f );
		const data = cases.get( f.slice( 0, -5 ) );
		let have;
		let want;
		if ( data ) {
			have = fs.readFileSync( p, 'utf8' );
			want = serialize( merge( JSON.parse( have ), data ), have );
		} else {
			// An aggregate file (e.g. battery.json): an array of named cases, one per line (ticket 0166).
			have = fs.readFileSync( p, 'utf8' );
			if ( !have.startsWith( '[\n{' ) ) {
				continue;
			}
			const list = JSON.parse( have );
			if ( !list.length || !list.every( ( c ) => c && cases.has( sanitize( String( c.name ) ) ) ) ) {
				continue;
			}
			const merged = list.map( ( c ) => merge( c, cases.get( sanitize( String( c.name ) ) ) ) );
			// Compared by value, bit for bit: these files were written by several tools (0.0 against 0, e-08
			// against e-8), and only a changed number is worth a rewrite.
			want = ( sameBits( list, merged ) ) ? have : '[\n' + merged.map( ( c ) => serialize( c, '' ) ).join( ',\n' ) + '\n]\n';
		}
		files += 1;
		if ( have === want ) {
			continue;
		}
		changed += 1;
		if ( CHECK ) {
			console.log( p );
		} else {
			fs.writeFileSync( p, want );
		}
	}
}
console.error( ( CHECK ? 'differ: ' : 'rewrote: ' ) + changed + ' of ' + files + ' matched JSON fixtures' );
process.exitCode = ( CHECK && changed ) ? 1 : 0;
