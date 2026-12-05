// target: lib/lapack/zlahqr/lib/base.js
// expect: naive
function unit( tempr, tempi ) {
	const rtemp = Math.sqrt( tempr * tempr + tempi * tempi );
	return tempr / rtemp;
}

export default unit;
