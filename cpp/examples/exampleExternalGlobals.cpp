/** \file
 *  Test of global parameters in external measurements of composed trajectories.
 *
 *  Create a composed trajectory (2 components, 5 points each) with a correlated
 *  3D external measurement of the external parameters (like a beam spot or a mass
 *  constraint), add global derivatives to the external measurement
 *  (GblTrajectory::addExternalGlobals), write it to a MP-II binary file and
 *  read it back.
 *
 *  The trajectory constructors with a precision matrix diagonalize the external
 *  measurement, the global derivatives refer to the external measurements as passed
 *  to the constructor. Independent of the diagonalization the external measurements
 *  in the binary file have to reproduce (with derivatives g, residual r, error s per entry):
 *   - sum(g*g^T/s^2) = G^T*P*G
 *   - sum(g*r/s^2)   = G^T*P*m
 *   - sum(g*d^T/s^2) = G^T*P*D (d: local derivatives)
 *
 *  with G the global derivatives, P the precision matrix, m the measurements and
 *  D the local derivatives of the external measurement.
 *  Checked for the Eigen constructors with precision matrix and vector (diagonal)
 *  and (with GBL_EIGEN_SUPPORT_ROOT) the ROOT constructor with precision matrix.
 *
 *  \remark Returns non-zero exit code in case of failure.
 */

#include <iostream>
#include <iomanip>
#include <cmath>
#include "GblTrajectory.h"
#include "GblUtilities.h"
#include "Mille/MilleFactory.h"
#include "Mille/MilleDecoder.h"

using namespace gbl;
using namespace Eigen;

/// Create the components of the composed trajectory (fixed input, no random numbers)
std::vector<std::pair<std::vector<GblPoint>, MatrixXd> > createComponents() {
	const unsigned int nComp = 2;
	const unsigned int nPts = 5;
	std::vector<std::pair<std::vector<GblPoint>, MatrixXd> > pointsAndTrafos;
	for (unsigned int iComp = 0; iComp < nComp; ++iComp) {
		std::vector<GblPoint> points;
		for (unsigned int iPt = 0; iPt < nPts; ++iPt) {
			Matrix5d jac = (iPt > 0) ? gblSimpleJacobian(1., 1., 0.3) : Matrix5d::Identity();
			GblPoint point(jac);
			const double x = iComp * nPts + iPt + 1.;
			Vector2d meas(0.001 * std::sin(x), 0.001 * std::cos(x));
			Vector2d prec(1.e4, 1.e4);
			point.addMeasurement(meas, prec);
			points.push_back(point);
		}
		pointsAndTrafos.push_back(
				std::make_pair(points, MatrixXd(Matrix5d::Identity())));
	}
	return pointsAndTrafos;
}

/// Check the external measurements in a MP-II record against the expectation, return number of failures
unsigned int checkRecord(const std::string &aName,
		const std::vector<Mille::MilleMeasurement> &aRecord, unsigned int nExt,
		const std::vector<int> &aLabels, const MatrixXd &expGPG,
		const VectorXd &expGPm, const MatrixXd &expGPD) {
	const unsigned int nLab = aLabels.size();
	const unsigned int nPar = expGPD.cols();
	MatrixXd sumGG = MatrixXd::Zero(nLab, nLab);
	VectorXd sumGr = VectorXd::Zero(nLab);
	MatrixXd sumGD = MatrixXd::Zero(nLab, nPar);
	// the external measurements are the last entries of the record
	if (aRecord.size() < nExt) {
		std::cout << " " << aName << ": record too short" << std::endl;
		return 1;
	}
	unsigned int nGlobal = 0;
	for (unsigned int iEntry = aRecord.size() - nExt; iEntry < aRecord.size(); ++iEntry) {
		const Mille::MilleMeasurement &entry = aRecord[iEntry];
		const double weight = 1. / (entry.uncertainty * entry.uncertainty);
		VectorXd g = VectorXd::Zero(nLab);
		for (unsigned int i = 0; i < entry.nGlobal(); ++i) {
			for (unsigned int k = 0; k < nLab; ++k)
				if (entry.globalLabels[i] == aLabels[k])
					g[k] += entry.globalDerivatives[i];
			++nGlobal;
		}
		VectorXd d = VectorXd::Zero(nPar);
		for (unsigned int i = 0; i < entry.nLocal(); ++i) {
			const int index = entry.localLabels[i]; // external parameters are the first local parameters
			if (index >= 1 and index <= int(nPar))
				d[index - 1] += entry.localDerivatives[i];
		}
		sumGG += weight * g * g.transpose();
		sumGr += weight * entry.measurement * g;
		sumGD += weight * g * d.transpose();
	}
	const double devGG = (sumGG - expGPG).norm() / expGPG.norm();
	const double devGr = (sumGr - expGPm).norm() / expGPm.norm();
	const double devGD = (sumGD - expGPD).norm() / expGPD.norm();
	const bool ok = nGlobal > 0 and devGG < 1.e-9 and devGr < 1.e-9 and devGD < 1.e-9;
	std::cout << " " << aName << ": global derivatives found " << (nGlobal > 0 ? "yes" : "no")
			<< ", G^T*P*G " << (devGG < 1.e-9 ? "OK" : "WRONG")
			<< ", G^T*P*m " << (devGr < 1.e-9 ? "OK" : "WRONG")
			<< ", G^T*P*D " << (devGD < 1.e-9 ? "OK" : "WRONG") << std::endl;
	return ok ? 0 : 1;
}

int main() {
	// external measurement (3D, correlated) of the 5 external parameters
	Matrix<double, 3, 5> extDer = Matrix<double, 3, 5>::Zero();
	extDer(0, 0) = 1.; // q/p
	extDer(1, 3) = 1.; // u
	extDer(2, 4) = 1.; // v
	extDer(2, 3) = 0.5;
	Vector3d extMeas(0.002, -0.001, 0.003);
	Matrix3d extCov;
	extCov << 4.e-4, 1.e-4, 0.5e-4,
			  1.e-4, 9.e-4, -2.e-4,
			  0.5e-4, -2.e-4, 16.e-4;
	Matrix3d extPrec = extCov.inverse();
	// global parameters of the external measurement (rows as passed to the constructor)
	std::vector<int> extLabels = { 101, 102 };
	MatrixXd extGlobals(3, 2);
	extGlobals << 1., 0.,
				  0., 1.,
				  0.5, -2.;

	// expectation (no diagonalization)
	const MatrixXd expGPG = extGlobals.transpose() * extPrec * extGlobals;
	const VectorXd expGPm = extGlobals.transpose() * extPrec * extMeas;
	const MatrixXd expGPD = extGlobals.transpose() * extPrec * extDer;
	// for the diagonal precision (vector)
	Vector3d extPrecDiag(1. / extCov(0, 0), 1. / extCov(1, 1), 1. / extCov(2, 2));
	const MatrixXd expGPGd = extGlobals.transpose() * extPrecDiag.asDiagonal() * extGlobals;
	const VectorXd expGPmd = extGlobals.transpose() * extPrecDiag.asDiagonal() * extMeas;
	const MatrixXd expGPDd = extGlobals.transpose() * extPrecDiag.asDiagonal() * extDer;

	std::cout << std::setprecision(6);
	std::cout << " Expected G^T*P*G:" << std::endl << expGPG << std::endl;
	std::cout << " Expected G^T*P*m: " << expGPm.transpose() << std::endl;

	const std::string fileName = "milleBinaryExtGlobals.dat";
	std::vector<std::string> names;
	unsigned int nErr = 0;
	{
		auto mille = Mille::spawnMilleRecord(fileName, true); // double precision
		double chi2, lostWeight;
		int ndf;

		// Eigen constructor, precision matrix (diagonalized)
		GblTrajectory trajM(createComponents(), extDer, extMeas, extPrec);
		trajM.addExternalGlobals(extLabels, extGlobals);
		if (not trajM.isValid() or trajM.fit(chi2, ndf, lostWeight)) {
			std::cout << " Fit failed (Eigen, matrix)" << std::endl;
			++nErr;
		}
		trajM.milleOut(mille);
		names.push_back("Eigen, precision matrix");

		// Eigen constructor, precision vector (diagonal)
		GblTrajectory trajV(createComponents(), extDer, extMeas, extPrecDiag);
		trajV.addExternalGlobals(extLabels, extGlobals);
		if (not trajV.isValid() or trajV.fit(chi2, ndf, lostWeight)) {
			std::cout << " Fit failed (Eigen, vector)" << std::endl;
			++nErr;
		}
		trajV.milleOut(mille);
		names.push_back("Eigen, precision vector");

#ifdef GBL_EIGEN_SUPPORT_ROOT
		// ROOT constructor, precision matrix (diagonalized)
		std::vector<std::pair<std::vector<GblPoint>, TMatrixD> > componentsRoot;
		for (auto &comp : createComponents()) {
			TMatrixD trafo(5, 5);
			trafo.UnitMatrix();
			componentsRoot.push_back(std::make_pair(comp.first, trafo));
		}
		TMatrixD extDerRoot(3, 5);
		TVectorD extMeasRoot(3);
		TMatrixDSym extPrecRoot(3);
		TMatrixD extGlobalsRoot(3, 2);
		for (unsigned int i = 0; i < 3; ++i) {
			extMeasRoot[i] = extMeas[i];
			for (unsigned int j = 0; j < 5; ++j)
				extDerRoot(i, j) = extDer(i, j);
			for (unsigned int j = 0; j < 3; ++j)
				extPrecRoot(i, j) = extPrec(i, j);
			for (unsigned int j = 0; j < 2; ++j)
				extGlobalsRoot(i, j) = extGlobals(i, j);
		}
		GblTrajectory trajR(componentsRoot, extDerRoot, extMeasRoot, extPrecRoot);
		trajR.addExternalGlobals(extLabels, extGlobalsRoot);
		if (not trajR.isValid() or trajR.fit(chi2, ndf, lostWeight)) {
			std::cout << " Fit failed (ROOT, matrix)" << std::endl;
			++nErr;
		}
		trajR.milleOut(mille);
		names.push_back("ROOT, precision matrix");
#endif

		// wrong size of derivatives matrix invalidates trajectory
		GblTrajectory trajW(createComponents(), extDer, extMeas, extPrec);
		trajW.addExternalGlobals(extLabels, MatrixXd::Ones(2, 2));
		std::cout << " Wrong size of global derivatives: trajectory "
				<< (trajW.isValid() ? "still valid (WRONG)" : "invalid (OK)") << std::endl;
		if (trajW.isValid())
			++nErr;
	} // closes binary file

	// read back and check
	auto reader = Mille::spawnMilleReader(fileName);
	if (not reader or not reader->open(fileName)) {
		std::cout << " Opening " << fileName << " failed" << std::endl;
		return 1;
	}
	Mille::MilleDecoder decoder;
	for (unsigned int iRec = 0; iRec < names.size(); ++iRec) {
		std::vector<Mille::MilleMeasurement> record;
		if (decoder.decode(*reader, record) != Mille::MilleDecoder::ReadResult::OK) {
			std::cout << " " << names[iRec] << ": reading record failed" << std::endl;
			++nErr;
			continue;
		}
		if (iRec == 1)
			nErr += checkRecord(names[iRec], record, 3, extLabels, expGPGd, expGPmd, expGPDd);
		else
			nErr += checkRecord(names[iRec], record, 3, extLabels, expGPG, expGPm, expGPD);
	}
	std::cout << (nErr ? " FAILED" : " OK") << std::endl;
	return nErr ? 1 : 0;
}
