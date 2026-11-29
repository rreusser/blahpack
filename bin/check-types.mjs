#!/usr/bin/env node

/**
* Checks the published TypeScript declarations as a consumer sees them
* (ticket 0134): installs the packed package into an empty project and
* type-checks CONSUMER below under `strict`, with `skipLibCheck` off (so every
* declaration the imports reach is checked too), once with
* `moduleResolution: nodenext` and once with `bundler`.
*
* CONSUMER calls the layout form, `.strided`, the root barrel and the
* ndarray-object form with the arrays a stdlib user has. Each of WRONG is then
* compiled on its own and must fail with its own error code: a wrong array
* type, a wrong option string, an ndarray of the wrong dtype, a missing
* argument.
*
* Usage:
*   node bin/check-types.mjs [--tarball <file.tgz>]   (default: npm pack, which runs prepack)
*/

import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import { spawnSync } from 'node:child_process';

const ROOT = path.resolve( import.meta.dirname, '..' );
const args = process.argv.slice( 2 );
const at = args.indexOf( '--tarball' );
const PKG = JSON.parse( fs.readFileSync( path.join( ROOT, 'package.json' ), 'utf8' ) ).name;
const TSC = path.join( ROOT, 'node_modules', 'typescript', 'bin', 'tsc' );

const CONSUMER = `
import Complex128Array from '@stdlib/array/complex128';
import zeros from '@stdlib/ndarray/zeros';
import zggev from '${PKG}/lapack/zggev';
import zggevNd from '${PKG}/lapack/zggev/ndarray';
import dgesvNd from '${PKG}/lapack/dgesv/ndarray';
import ddot from '${PKG}/blas/ddot';
import { dgemm, dgemmStrided } from '${PKG}';

// Layout form: order, leading dimensions, WORK = null allocates.
const N = 3;
const A = new Complex128Array( N * N );
const B = new Complex128Array( N * N );
const info: number = zggev( 'column-major', 'compute-vectors', 'no-vectors', N, A, N, B, N, new Complex128Array( N ), 1, new Complex128Array( N ), 1, new Complex128Array( N * N ), N, new Complex128Array( N * N ), N, null, null );

// Offset form, attached as .strided and from the barrel.
const x = new Float64Array( [ 1, 2, 3 ] );
const d: number = ddot( 3, x, 1, x, 1 ) + ddot.strided( 3, x, 1, 0, x, 1, 0 );
dgemm( 'column-major', 'no-transpose', 'no-transpose', 1, 1, 1, 1, x, 1, x, 1, 0, x, 1 );
dgemmStrided( 'no-transpose', 'no-transpose', 1, 1, 1, 1, x, 1, 1, 0, x, 1, 1, 0, 0, x, 1, 1, 0 );

// ndarray-object form: stdlib ndarrays as they come.
const An = zeros( [ 3, 3 ], { 'dtype': 'complex128' } );
const Bn = zeros( [ 3, 3 ], { 'dtype': 'complex128' } );
const r = zggevNd( 'compute-vectors', 'no-vectors', An, Bn );
const rinfo: number = r.info;
const alpha = r.ALPHA;
const s = dgesvNd( zeros( [ 3, 3 ], { 'dtype': 'float64' } ), zeros( [ 3, 1 ], { 'dtype': 'float64' } ) );
const ipiv = s.IPIV;

export { info, d, rinfo, alpha, ipiv };
`;

// Calls a consumer must get a type error for, each with its TypeScript code.
const PRELUDE = CONSUMER.slice( 0, CONSUMER.indexOf( '// Layout form' ) ) + `
const N = 3;
const x = new Float64Array( 3 );
const An = zeros( [ 3, 3 ], { 'dtype': 'complex128' } );
const Bn = zeros( [ 3, 3 ], { 'dtype': 'complex128' } );
export { N, x, An, Bn, zggev, zggevNd, dgesvNd, ddot, dgemm, dgemmStrided, Complex128Array };
`;
const WRONG = [
	{ 'what': 'Float64Array where the layout form takes Complex128Array', 'code': 'TS2345', 'call': "zggev( 'column-major', 'compute-vectors', 'no-vectors', N, x, N, x, N, x, 1, x, 1, x, N, x, N, null, null );" },
	{ 'what': 'an option string the routine does not take', 'code': 'TS2345', 'call': "zggevNd( 'compute-everything', 'no-vectors', An, Bn );" },
	{ 'what': 'a float64 ndarray where complex128 is required', 'code': 'TS2345', 'call': "zggevNd( 'compute-vectors', 'no-vectors', zeros( [ 3, 3 ], { 'dtype': 'float64' } ), Bn );" },
	{ 'what': 'a missing argument', 'code': 'TS2554', 'call': 'ddot( 3, x, 1, x );' }
];

function run( cmd, argv, cwd ) {
	const r = spawnSync( cmd, argv, { cwd, encoding: 'utf8' } );
	if ( r.status !== 0 ) {
		process.stdout.write( r.stdout || '' );
		process.stderr.write( r.stderr || '' );
		throw new Error( `${cmd} ${argv.join( ' ' )} failed in ${cwd}` );
	}
	return r.stdout;
}

const work = fs.mkdtempSync( path.join( os.tmpdir(), 'check-types-' ) );
try {
	let tarball;
	if ( at >= 0 ) {
		tarball = path.resolve( args[ at + 1 ] );
	} else {
		const out = run( 'npm', [ 'pack', '--silent', '--pack-destination', work ], ROOT ).trim().split( '\n' ).pop();
		tarball = path.join( work, out );
	}
	const proj = path.join( work, 'consumer' );
	fs.mkdirSync( proj );
	fs.writeFileSync( path.join( proj, 'package.json' ), JSON.stringify( { 'name': 'consumer', 'private': true, 'type': 'module' } ) );
	run( 'npm', [ 'install', '--silent', '--no-audit', '--no-fund', tarball ], proj );
	fs.writeFileSync( path.join( proj, 'consumer.ts' ), CONSUMER );
	const failed = [];
	for ( const resolution of [ 'nodenext', 'bundler' ] ) {
		const config = {
			'compilerOptions': {
				'strict': true,
				'noEmit': true,
				'skipLibCheck': false,
				'target': 'es2022',
				'module': ( resolution === 'nodenext' ) ? 'nodenext' : 'esnext',
				'moduleResolution': resolution,
				'types': []
			},
			'files': [ 'consumer.ts' ]
		};
		fs.writeFileSync( path.join( proj, 'tsconfig.json' ), JSON.stringify( config, null, 1 ) );
		const r = spawnSync( process.execPath, [ TSC, '-p', proj ], { cwd: proj, encoding: 'utf8' } );
		if ( r.status === 0 ) {
			console.log( `types (${resolution}): consumer type-checks` );
		} else {
			failed.push( resolution );
			console.error( `types (${resolution}): FAIL\n` + ( r.stdout || '' ).split( '\n' ).slice( 0, 30 ).join( '\n' ) );
		}
		// Each wrong call alone: it must fail, with its code, in that file.
		// (The declarations were checked above; skipLibCheck keeps this fast.)
		let rejected = 0;
		WRONG.forEach( ( w, i ) => {
			const file = `wrong${i}.ts`;
			fs.writeFileSync( path.join( proj, file ), PRELUDE + w.call + '\n' );
			const cfg = Object.assign( {}, config, { 'files': [ file ] } );
			cfg.compilerOptions = Object.assign( {}, config.compilerOptions, { 'skipLibCheck': true } );
			fs.writeFileSync( path.join( proj, 'tsconfig.json' ), JSON.stringify( cfg, null, 1 ) );
			const q = spawnSync( process.execPath, [ TSC, '-p', proj ], { cwd: proj, encoding: 'utf8' } );
			const out = q.stdout || '';
			const errs = out.split( '\n' ).filter( ( l ) => /error TS\d+/.test( l ) );
			if ( q.status === 0 || !errs.some( ( l ) => l.startsWith( file ) && l.includes( w.code ) ) ) {
				failed.push( `${resolution}: ${w.what}` );
				console.error( `types (${resolution}): FAIL ${w.what} must be ${w.code}; tsc said:\n${out || '(no error)'}` );
			} else {
				rejected += 1;
			}
		} );
		console.log( `types (${resolution}): ${rejected} of ${WRONG.length} wrong calls rejected` );
	}
	if ( failed.length ) {
		process.exit( 1 );
	}
	console.log( 'types OK' );
} finally {
	fs.rmSync( work, { recursive: true, force: true } );
}
