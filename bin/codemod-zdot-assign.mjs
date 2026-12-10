#!/usr/bin/env node
/**
* Rewrites internal callers of zdotc/zdotu to the non-allocating zdotcAssign/zdotuAssign forms (ticket 0170).
*
*   v = zdotc( args );   ...real( v )...imag( v )...   ->   zdotcAssign( args, DOT, 0 ); vR = DOT[ 0 ]; vI = DOT[ 1 ];   ...vR...vI...
*   x = real( zdotc( args ) );                          ->   zdotcAssign( args, DOT, 0 ); x = DOT[ 0 ];
*
* Only a variable whose every use is the declaration, a whole-statement assignment from zdotc/zdotu, real()/imag() or
* .re/.im is rewritten; anything else is listed and left alone. DOT is a module-level Float64Array( 2 ), read right
* after the call that fills it.
*
*   node bin/codemod-zdot-assign.mjs [--write] [files...]   (default: every lib/<pkg>/<routine>/lib/base.js)
*/
import fs from 'node:fs';
import { parse } from 'acorn';
import * as walk from 'acorn-walk';

const argv = process.argv.slice( 2 );
const write = argv.includes( '--write' );
let files = argv.filter( ( x ) => !x.startsWith( '--' ) );
if ( !files.length ) files = fs.globSync( 'lib/*/*/lib/base.js' ).filter( ( f ) => !/\/blas\/zdot[cu]\//.test( f ) );
const DOTRE = /^zdot[cu]$/;
let nVars = 0, nInline = 0;
const left = [];

for ( const f of files ) {
	let src = fs.readFileSync( f, 'utf8' );
	if ( !/\bzdot[cu]\(/.test( src ) ) continue;
	const ast = parse( src, { ecmaVersion: 'latest', sourceType: 'module', locations: true } );
	const idents = new Set(); walk.simple( ast, { Identifier( n ) { idents.add( n.name ); } } );
	const edits = [];
	const used = new Set(); // zdotc / zdotu forms now called through Assign
	const where = ( n ) => f.split( '/' )[ 2 ] + ':' + n.loc.start.line;
	const fns = []; walk.full( ast, ( n ) => { if ( /^Function(Declaration|Expression)$|^ArrowFunctionExpression$/.test( n.type ) ) fns.push( n ); } );
	const done = new Set();
	for ( const fn of fns ) {
		const vars = new Map(); // name -> [ {id, parentChain} ]
		walk.fullAncestor( fn.body, ( n, anc ) => {
			if ( n.type !== 'Identifier' ) return;
			const inner = [ ...anc ].reverse().find( ( a, i ) => i > 0 && /Function/.test( a.type ) );
			if ( inner !== fn && inner !== undefined && fns.includes( inner ) && inner !== fn ) return; // belongs to a nested function
			if ( !vars.has( n.name ) ) vars.set( n.name, [] );
			vars.get( n.name ).push( anc.slice() );
		} );
		// candidate variables: assigned from a zdot call somewhere in fn
		for ( const [ v, refs ] of vars ) {
			const isZdotAssign = ( anc ) => { const id = anc[ anc.length - 1 ], p = anc[ anc.length - 2 ]; return ( p.type === 'AssignmentExpression' && p.left === id && p.right.type === 'CallExpression' && DOTRE.test( p.right.callee.name ) ) || ( p.type === 'VariableDeclarator' && p.id === id && p.init && p.init.type === 'CallExpression' && DOTRE.test( p.init.callee.name ) ); };
			if ( !refs.some( isZdotAssign ) ) continue;
			let ok = true; const plan = [];
			for ( const anc of refs ) {
				const id = anc[ anc.length - 1 ], p = anc[ anc.length - 2 ], s = anc[ anc.length - 3 ], blk = anc[ anc.length - 4 ];
				if ( p.type === 'MemberExpression' && p.object === id && !p.computed && /^(re|im)$/.test( p.property.name ) ) { plan.push( { kind: 'part', node: p, im: p.property.name === 'im', anc } ); continue; }
				if ( p.type === 'CallExpression' && /^(real|imag)$/.test( p.callee.name ) && p.arguments[ 0 ] === id ) { plan.push( { kind: 'part', node: p, im: p.callee.name === 'imag', anc } ); continue; }
				if ( p.type === 'AssignmentExpression' && p.left === id && p.right.type === 'CallExpression' && DOTRE.test( p.right.callee.name ) && s.type === 'ExpressionStatement' && blk && /^(BlockStatement|SwitchCase)$/.test( blk.type ) ) { plan.push( { kind: 'assign', stmt: s, call: p.right, blk } ); continue; }
				if ( p.type === 'VariableDeclarator' && p.id === id && !p.init && s.type === 'VariableDeclaration' ) { plan.push( { kind: 'decl', node: p, stmt: s } ); continue; }
				if ( p.type === 'VariableDeclarator' && p.id === id && p.init && p.init.type === 'CallExpression' && DOTRE.test( p.init.callee.name ) && s.type === 'VariableDeclaration' && s.declarations.length === 1 && blk && /^(BlockStatement|SwitchCase)$/.test( blk.type ) ) { plan.push( { kind: 'declinit', stmt: s, call: p.init, blk } ); continue; }
				ok = false; left.push( where( id ) + ' ' + v + ': used as ' + p.type + ( p.type === 'CallExpression' ? ' arg of ' + ( p.callee.name || p.callee.property?.name ) : '' ) );
				break;
			}
			if ( !ok ) continue;
			// Direct mode: every part read is a whole statement `X = real( v )` (or `const X = …`) among the statements that
			// directly follow an assignment from zdot, before anything else runs; then those copies read DOT and v goes away.
			const parts = plan.filter( ( x ) => x.kind === 'part' );
			const copyStmt = ( x ) => { const a = x.anc; const st = a[ a.length - 3 ], st2 = a[ a.length - 4 ]; if ( st.type === 'AssignmentExpression' && st.right === x.node && st.left.type === 'Identifier' && st2.type === 'ExpressionStatement' ) return st2; if ( st.type === 'VariableDeclarator' && st.init === x.node && st2.type === 'VariableDeclaration' && st2.declarations.length === 1 ) return st2; return null; };
			const follows = ( stmt ) => plan.some( ( y ) => { if ( y.kind !== 'assign' && y.kind !== 'declinit' ) return false; const body = y.blk.body || y.blk.consequent; const i = body.indexOf( y.stmt ); let j = i + 1; while ( j < body.length && body[ j ] !== stmt ) { const t = body[ j ]; if ( !copyLike( t ) ) return false; j++; } return j < body.length; } );
			const copyLike = ( t ) => { let calls = 0; walk.simple( t, { CallExpression( c ) { if ( !/^(real|imag)$/.test( c.callee.name ) ) calls++; } } ); return calls === 0 && /^(ExpressionStatement|VariableDeclaration)$/.test( t.type ); };
			const direct = parts.length > 0 && parts.every( ( x ) => { const st = copyStmt( x ); return st && follows( st ); } );
			if ( direct ) {
				for ( const x of plan ) {
					if ( x.kind === 'part' ) edits.push( { s: x.node.start, e: x.node.end, t: x.im ? 'DOT[ 1 ]' : 'DOT[ 0 ]' } );
					else if ( x.kind === 'decl' ) { const d = x.stmt; if ( d.declarations.length === 1 ) edits.push( { s: d.start, e: d.end, t: '' } ); else { const i = d.declarations.indexOf( x.node ); const nx = d.declarations[ i + 1 ], pv = d.declarations[ i - 1 ]; if ( nx ) edits.push( { s: x.node.start, e: nx.start, t: '' } ); else edits.push( { s: pv.end, e: x.node.end, t: '' } ); } }
					else { const nm = x.call.callee.name; used.add( nm ); const args = src.slice( x.call.arguments[ 0 ].start, x.call.arguments[ x.call.arguments.length - 1 ].end ); edits.push( { s: x.stmt.start, e: x.stmt.end, t: `${nm}Assign( ${args}, DOT, 0 );` } ); done.add( x.call ); }
				}
				nVars++;
				continue;
			}
			const useR = parts.some( ( x ) => !x.im ), useI = parts.some( ( x ) => x.im );
			let R = v + 'R', I = v + 'I';
			if ( idents.has( R ) || idents.has( I ) ) { R = v + 'Re'; I = v + 'Im'; }
			if ( idents.has( R ) || idents.has( I ) ) { left.push( f + ' ' + v + ': name clash' ); continue; }
			for ( const x of plan ) {
				if ( x.kind === 'part' ) edits.push( { s: x.node.start, e: x.node.end, t: x.im ? I : R } );
				else if ( x.kind === 'decl' ) edits.push( { s: x.node.start, e: x.node.end, t: [ useR && R, useI && I ].filter( Boolean ).join( ', ' ) } );
				else {
					const indent = src.slice( src.lastIndexOf( '\n', x.stmt.start ) + 1, x.stmt.start );
					const nm = x.call.callee.name; used.add( nm );
					const args = src.slice( x.call.arguments[ 0 ].start, x.call.arguments[ x.call.arguments.length - 1 ].end );
					const kw = x.kind === 'declinit' ? x.stmt.kind + ' ' : '';
					edits.push( { s: x.stmt.start, e: x.stmt.end, t: `${nm}Assign( ${args}, DOT, 0 );` + ( useR ? `\n${indent}${kw}${R} = DOT[ 0 ];` : '' ) + ( useI ? `\n${indent}${kw}${I} = DOT[ 1 ];` : '' ) } );
					done.add( x.call );
				}
			}
			nVars++;
		}
	}
	// inline real( zdot( args ) ) / imag( zdot( args ) ) in a statement of a block
	walk.fullAncestor( ast, ( n, anc ) => {
		if ( n.type !== 'CallExpression' || !DOTRE.test( n.callee.name ) || done.has( n ) ) return;
		const p = anc[ anc.length - 2 ];
		if ( !( p.type === 'CallExpression' && /^(real|imag)$/.test( p.callee.name ) && p.arguments[ 0 ] === n ) ) { if ( !anc.some( ( a ) => a.type === 'AssignmentExpression' && a.right === n ) && !anc.some( ( a ) => a.type === 'VariableDeclarator' && a.init === n ) ) left.push( where( n ) + ' ' + n.callee.name + '(): used as ' + p.type ); return; }
		const i = anc.length - 3; let k = i; while ( k > 0 && !/Statement$|^VariableDeclaration$/.test( anc[ k ].type ) ) k--;
		const stmt = anc[ k ], blk = anc[ k - 1 ];
		if ( !blk || !/^(BlockStatement|SwitchCase)$/.test( blk.type ) || !/^(ExpressionStatement|VariableDeclaration)$/.test( stmt.type ) ) { left.push( where( n ) + ' inline ' + n.callee.name + '() not in a simple statement' ); return; }
		let calls = 0; walk.simple( stmt, { CallExpression( c ) { if ( !/^(real|imag)$/.test( c.callee.name ) && c.callee.type !== 'MemberExpression' ) calls++; } } );
		if ( calls !== 1 ) { left.push( where( n ) + ' inline ' + n.callee.name + '(): statement makes other calls' ); return; }
		const indent = src.slice( src.lastIndexOf( '\n', stmt.start ) + 1, stmt.start );
		const args = src.slice( n.arguments[ 0 ].start, n.arguments[ n.arguments.length - 1 ].end );
		used.add( n.callee.name );
		edits.push( { s: stmt.start, e: stmt.start, t: `${n.callee.name}Assign( ${args}, DOT, 0 );\n${indent}` } );
		edits.push( { s: p.start, e: p.end, t: p.callee.name === 'imag' ? 'DOT[ 1 ]' : 'DOT[ 0 ]' } );
		nInline++;
	} );
	if ( !edits.length ) continue;
	edits.sort( ( a, b ) => b.s - a.s || b.e - a.e );
	for ( const e of edits ) src = src.slice( 0, e.s ) + e.t + src.slice( e.e );
	if ( idents.has( 'DOT' ) ) { left.push( f + ': DOT already defined; not written' ); continue; }
	// imports: add the Assign form; drop the default if nothing calls it any more
	for ( const nm of used ) {
		const re = new RegExp( `^import ${nm} from '([^']+/${nm}/lib/base\\.js)';$`, 'm' );
		const m = src.match( re ); if ( !m ) { left.push( f + ': no default import of ' + nm ); continue; }
		const still = new RegExp( `\\b${nm}\\(` ).test( src.replace( /\/\*[\s\S]*?\*\//g, '' ).replace( /\/\/.*$/gm, '' ) );
		src = src.replace( re, still ? `import ${nm}, { ${nm}Assign } from '${m[ 1 ]}';` : `import { ${nm}Assign } from '${m[ 1 ]}';` );
	}
	const block = '// zdotc/zdotu results: filled by zdot?Assign and read back right after the call\nconst DOT = new Float64Array( 2 );\n';
	if ( src.includes( '// VARIABLES //\n' ) ) src = src.replace( '// VARIABLES //\n', '// VARIABLES //\n\n' + block );
	else if ( src.includes( '\n// MAIN //\n' ) ) src = src.replace( '\n// MAIN //\n', '\n// VARIABLES //\n\n' + block + '\n\n// MAIN //\n' );
	else { const imps = [ ...src.matchAll( /^import .*;$/gm ) ]; const at = imps.length ? imps[ imps.length - 1 ].index + imps[ imps.length - 1 ][ 0 ].length + 1 : 0; src = src.slice( 0, at ) + '\n\n// VARIABLES //\n\n' + block + src.slice( at ); }
	// drop real/imag imports nothing uses now
	for ( const nm of [ 'real', 'imag' ] ) {
		const body = src.replace( /^import .*$/gm, '' ).replace( /\/\*[\s\S]*?\*\//g, '' ).replace( /\/\/.*$/gm, '' );
		if ( new RegExp( `\\b${nm}\\b` ).test( body ) ) continue;
		src = src.replace( new RegExp( `^import ${nm} from '[^']+';\\n`, 'm' ), '' );
		src = src.replace( /^import \{([^}]*)\} from '([^']*util\.js)';$/m, ( all, names, from ) => { const keep = names.split( ',' ).map( ( x ) => x.trim() ).filter( ( x ) => x && x !== nm ); return keep.length ? `import { ${keep.join( ', ' )} } from '${from}';` : ''; } );
	}
	if ( write ) fs.writeFileSync( f, src );
}
console.log( `rewrote ${nVars} result variables and ${nInline} inline calls` + ( write ? '' : ' (dry run)' ) );
if ( left.length ) { console.log( 'left alone:' ); left.forEach( ( x ) => console.log( '  ' + x ) ); }
