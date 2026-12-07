/*
 * GNU GPL v3 License
 *
 * Copyright 2019 Concetta D'Amato
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

package org.geoframe.whetgeo1d.solvers;

import static org.hortonmachine.gears.libs.modules.HMConstants.isNovalue;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;

import org.geoframe.closureequation.closureequation.Parameters;
import org.geoframe.whetgeo1d.core.equationstate.EquationStateFactory.StateEquationModel;
import org.geoframe.closureequation.closureequation.SoilWaterRetentionCurveFactory.SWRC_MODEL;
import org.geoframe.closureequation.conductivitymodel.ConductivityEquationFactory.CE_MODEL;
import org.geoframe.closureequation.conductivitymodel.UnsaturatedHydraulicConductivityTemperatureFactory.UHC_TEMPERATURE_MODEL;
import org.geoframe.closureequation.interfaceconductivity.SimpleInterfaceConductivityFactory.SIC_TYPE;
import org.geoframe.closureequation.equationstate.EquationState;
import org.geoframe.whetgeo1d.core.boundaryconditions.IBoundaryCondition;
import org.geoframe.whetgeo1d.core.boundaryconditions.IBoundaryCondition.RichardsBoundaryConditionType;
import org.geoframe.whetgeo1d.core.derivedquantities.ComputeQuantitiesRichards;
import org.geoframe.whetgeo1d.core.derivedquantities.ComputeQuantitiesRichardsRoot;
import org.geoframe.whetgeo1d.core.finitevolume.Richards1DKernel;
import org.geoframe.whetgeo1d.core.state.WGGeometry;
import org.geoframe.whetgeo1d.core.state.WGProblemQuantities;
import org.hortonmachine.gears.libs.modules.HMModel;

import oms3.annotations.Author;
import oms3.annotations.Bibliography;
import oms3.annotations.Description;
import oms3.annotations.Documentation;
import oms3.annotations.Execute;
import oms3.annotations.In;
import oms3.annotations.Keywords;
import oms3.annotations.License;
import oms3.annotations.Out;
import oms3.annotations.Unit;

@Description("Solve the Richards equation for the 1D domain, with a stressed evapotranspiration sink term for plant root water uptake.")
@Documentation("")
@Author(name = "Concetta D'Amato, Niccolo' Tubini, and Riccardo Rigon", contact = "")
@Keywords("Hydrology, Richards, Infiltration, Root water uptake, Evapotranspiration")
@Bibliography("Casulli (2010)")
//@Label()
//@Name()
//@Status()
@License("General Public License Version 3 (GPLv3)")
public class RichardsSolverWithRootWaterUptake1D extends HMModel {

	/*
	 * SOIL PARAMETERS
	 */
	@Description("The hydraulic conductivity at saturation")
	@In
	@Unit("m/s")
	public double[] ks;

	@Description("Saturated water content")
	@In
	@Unit("-")
	public double[] thetaS;

	@Description("Residual water content")
	@In
	@Unit("-")
	public double[] thetaR;

	@Description("Water content at the whilting point")
	@In
	@Unit("-")
	public double[] thetaWP;

	@Description("Water content at field capacity")
	@In
	@Unit("-")
	public double[] thetaFC;

	@Description("First parameter of SWRC")
	@In
	@Unit("-")
	public double[] par1SWRC;

	@Description("Second parameter of SWRC")
	@In
	@Unit("-")
	public double[] par2SWRC;

	@Description("Third parameter of SWRC")
	@In
	@Unit("-")
	public double[] par3SWRC;

	@Description("Fourth parameter of SWRC")
	@In
	@Unit("-")
	public double[] par4SWRC;

	@Description("Fifth parameter of SWRC")
	@In
	@Unit("-")
	public double[] par5SWRC;

	@Description("Aquitard compressibility")
	@In
	@Unit("1/Pa")
	public double[] alphaSpecificStorage;

	@Description("Water compressibility")
	@In
	@Unit("1/Pa")
	public double[] betaSpecificStorage;

	@Description("Coefficient for water suction dependence on temperature")
	@In
	@Unit("K")
	public double beta0 = -776.45;

	@Description("Reference temperature for soil water content")
	@In
	@Unit("K")
	public double referenceTemperatureSWRC = 278.15;

	@Description("Control volume label defining the rheology")
	@In
	@Unit("-")
	public int[] inEquationStateID;

	@Description("Control volume label defining the set of the paramters")
	@In
	@Unit("-")
	public int[] inParameterID;

	/*
	 * MODELS - closure equation - conductivity model - interface conductivity model
	 */
	@Description("Closure equation model for the soil water retention curve. Use SWRC_MODEL enum.")
	@In
	public SWRC_MODEL[] closureEquationModel;

	@Description("Equation state model. Use StateEquationModel enum.")
	@In
	public StateEquationModel[] equationStateModel;

	@Description("Unsaturated hydraulic conductivity model. Use CE_MODEL enum.")
	@In
	public CE_MODEL[] hydraulicConductivityModel;

	@Description("Temperature dependence model of the unsaturated hydraulic conductivity. Use UHC_TEMPERATURE_MODEL enum.")
	@In
	public UHC_TEMPERATURE_MODEL hydraulicConductivityTemperatureModel;

	@Description("Method to compute the hydraulic conductivity at the control volume interfaces. Use SIC_TYPE enum.")
	@In
	public SIC_TYPE interfaceHydraulicConductivityType;

	/*
	 * INITIAL CONDITION
	 */
	@Description("Initial condition for water suction read from grid NetCDF file")
	@In
	@Unit("m")
	public double[] psiIC;

	@Description("Initial condition for temperature read from grid NetCDF file")
	@In
	@Unit("K")
	public double[] temperature;

	/*
	 * GEOMETRY
	 */
	@Description("z coordinate read from grid NetCDF file")
	@In
	@Unit("m")
	public double[] z;

	@Description("Space delta to compute gradients read from grid NetCDF file")
	@In
	@Unit("m")
	public double[] spaceDeltaZ;

	@Description("Length of control volumes read from grid NetCDF file")
	@In
	@Unit("m")
	public double[] controlVolume;

	@Description("Maximum ponding depth")
	@In
	@Unit("m")
	public double maxPonding;

	@Description("Coefficient for seepage model")
	@In
	public double seepageCoefficient;

	/*
	 * TIME STEP
	 */
	@Description("Time amount at every time-loop")
	@In
	@Unit("s")
	public double tTimeStep;

	@Description("Time step of integration")
	@In
	@Unit("s")
	public double timeDelta;

	/*
	 * ITERATION PARAMETERS
	 */
	@Description("Tolerance for Newton iteration")
	@In
	public double newtonTolerance;

	@Description("Control parameter for nested Newton algorithm:" + "0 --> simple Newton method"
			+ "1 --> nested Newton method")
	@In
	public int nestedNewton;

	@Description("Damped factor for Newton algorithm")
	@In
	public double delta = 0.0;

	@Description("Number of Picard iteration to update the diffusive flux matrix")
	@In
	public int picardIteration = 1;

	/*
	 * BOUNDARY CONDITIONS
	 */
	@Description("The station ID in the timeseries file")
	@In
	@Unit("-")
	public int stationID;

	@Description("The HashMap with the time series of the boundary condition at the top of soil column")
	@In
	@Unit("m")
	public HashMap<Integer, double[]> inTopBC;

	@Description("It is possibile to chose between 2 different kind "
			+ "of boundary condition at the top of the domain: " + "- Dirichlet boundary condition --> Top Dirichlet"
			+ "- Neumann boundary condition --> Top Neumann")
	@In
	public RichardsBoundaryConditionType topBCType;

	@Description("The HashMap with the time series of the boundary condition at the bottom of soil column")
	@In
	@Unit("m")
	public HashMap<Integer, double[]> inBottomBC;

	@Description("")
	@In
	@Unit("")
	public HashMap<Integer, double[]> inSaveDate;

	@Description("It is possibile to chose among 3 different kind "
			+ "of boundary condition at the bottom of the domain: "
			+ "- Dirichlet boundary condition --> Bottom Dirichlet" + "- Neumann boundary condition --> Bottom Neumann"
			+ "- Impervious boundary condition --> Bottom Impervious")
	@In
	public RichardsBoundaryConditionType bottomBCType;

	@Description("The current date of the simulation.")
	@In
	@Out
	public String inCurrentDate;

	/*
	 * LYSIMETER
	 */

	@Description("Stressed Evapotranspiration for each layer")
	@In
	@Unit("mm")
	public double[] stressedETs;

	/*
	 * OUTPUT
	 */
	@Description("Water suction")
	@Out
	@Unit("m")
	public double[] outWaterSuctions;

	@Description("Water content")
	@Out
	@Unit("-")
	public double[] outWaterContent;

	@Description("Control volume water volume")
	@Out
	@Unit("m")
	public double[] outVolumes;

	@Description("Degree of saturation")
	@Out
	@Unit("-")
	public double[] outSaturationDegree;

	@Description("Darcy velocity")
	@Out
	@Unit("m s-1")
	public double[] outDarcyVelocity;

	@Description("Darcy velocity, capillary component")
	@Out
	@Unit("m s-1")
	public double[] outDarcyVelocityCapillary;

	@Description("Darcy velocity, gravity component")
	@Out
	@Unit("m s-1")
	public double[] outDarcyVelocityGravity;

	@Description("Pore water velocity")
	@Out
	@Unit("m s-1")
	public double[] outPoreVelocity;

	@Description("Celerity")
	@Out
	@Unit("m s-1")
	public double[] outCelerity;

	@Description("Kinematic ratio")
	@Out
	@Unit("-")
	public double[] outKinematicRatio;

	@Description("Error in water volume")
	@Out
	public double outErrorVolume;

	@Description("Applied top boundary condition value")
	@Out
	public double outTopBCValue;

	@Description("Applied bottom boundary condition value")
	@Out
	public double outBottomBCValue;

	@Description("Surface runoff")
	@Out
	public double outRunOff;

	@Description("Root water uptake actually applied to each control volume in one sub-step of length "
			+ "timeDelta (the whole step when timeDelta = tTimeStep), after the wilting-point clamp - as "
			+ "opposed to the requested @In stressedETs [mm per step], which the clamp may reduce")
	@Out
	@Unit("m")
	public double[] outAppliedRootUptake;

	@Description("ArrayList of variable to be stored in the buffer writer")
	@Out
	public ArrayList<double[]> outputToBuffer;

	@Out
	public boolean doProcess0;

	@Description("Control variable")
	@Out
	public boolean doProcessBuffer;

	//////////////////////////////////////////
	//////////////////////////////////////////

	@Description("Maximun number of Newton iterations")
	private final int MAXITER_NEWT = 50;

	@Description("Number of control volume for domain discetrization")
	@Unit(" ")
	private int KMAX;

	@Description("It is needed to iterate on the date")
	private int step;

	@Description("Control value to save output:" + "- 1 save the current time step output" + "- 0 do not save")
	private double saveDate;

	@Description("Temporary variable to read boundary conditions")
	private double tmpBCValue;

	private Richards1DKernel richardsSolver;
	private WGProblemQuantities variables;
	private WGGeometry geometry;
	private Parameters parameters;
	private ComputeQuantitiesRichards computeQuantitiesRichards;
	private ComputeQuantitiesRichardsRoot computeQuantitiesRichardsRoot;
	private IBoundaryCondition topBoundaryCondition;
	private IBoundaryCondition bottomBoundaryCondition;

	@Execute
	public void solve() {

		if (step == 0) {
			KMAX = psiIC.length;

			variables = new WGProblemQuantities(psiIC, temperature, inEquationStateID, inParameterID);
			geometry = new WGGeometry(z, spaceDeltaZ, controlVolume);
			parameters = new Parameters(referenceTemperatureSWRC, beta0, thetaS, thetaR, par1SWRC, par2SWRC,
					par3SWRC, par4SWRC, par5SWRC, ks, alphaSpecificStorage, betaSpecificStorage);

			computeQuantitiesRichards = new ComputeQuantitiesRichards(closureEquationModel, equationStateModel,
					hydraulicConductivityModel, hydraulicConductivityTemperatureModel, interfaceHydraulicConductivityType, topBCType, bottomBCType,
					variables, geometry, parameters);
			computeQuantitiesRichardsRoot = new ComputeQuantitiesRichardsRoot(thetaWP, thetaFC, variables, geometry,
					parameters);

			outputToBuffer = new ArrayList<double[]>();

			variables.seepageCoefficient = seepageCoefficient;

			List<EquationState> equationState = computeQuantitiesRichards.getRichardsStateEquation();

			topBoundaryCondition = IBoundaryCondition.createRichardsSimpleBoundaryCondition(topBCType);
			bottomBoundaryCondition = IBoundaryCondition.createRichardsSimpleBoundaryCondition(bottomBCType);

			richardsSolver = new Richards1DKernel(topBoundaryCondition, bottomBoundaryCondition, KMAX,
					nestedNewton, newtonTolerance, delta, MAXITER_NEWT, equationState);

			stressedETs = new double[KMAX];
		} // close step==0

		doProcessBuffer = false;

		variables.richardsTopBCValue = 0.0;
		tmpBCValue = inTopBC.get(stationID)[0];
		if (isNovalue(tmpBCValue))
			tmpBCValue = 0;
		if (topBCType == RichardsBoundaryConditionType.TOP_NEUMANN
				|| topBCType == RichardsBoundaryConditionType.TOP_COUPLED) {
			variables.richardsTopBCValue = (tmpBCValue / 1000) / tTimeStep;
		} else {
			variables.richardsTopBCValue = tmpBCValue / 1000;
		}

		variables.richardsBottomBCValue = 0.0;
		if (inBottomBC != null) {
			tmpBCValue = inBottomBC.get(stationID)[0];
			if (isNovalue(tmpBCValue))
				tmpBCValue = 0;
			variables.richardsBottomBCValue = tmpBCValue;
		}

		if (inSaveDate != null) {
			saveDate = inSaveDate.get(stationID)[0];
		}

		computeQuantitiesRichardsRoot.computeEvapoTranspirations(KMAX, tTimeStep, timeDelta, stressedETs);

		outputToBuffer.clear();

		double sumTimeDelta = 0;

		computeQuantitiesRichards.resetRunOff();

		while (sumTimeDelta < tTimeStep) {

			if (sumTimeDelta + timeDelta > tTimeStep) {
				timeDelta = tTimeStep - sumTimeDelta;
			}
			sumTimeDelta = sumTimeDelta + timeDelta;

			/*
			 * Compute water volumes
			 */
			computeQuantitiesRichards.computeWaterVolume(KMAX);

			/*
			 * Compute xStar
			 */
			computeQuantitiesRichards.computeXStar(KMAX);

			/*
			 * Check the sink term for ET
			 */
			computeQuantitiesRichardsRoot.checkEvapoTranspirations(KMAX);

			/*
			 * Solve PDE
			 */
			for (int picard = 0; picard < picardIteration; picard++) {

				/*
				 * Compute hydraulic conductivity
				 * 
				 */
				computeQuantitiesRichards.computeHydraulicConductivity(KMAX);
				computeQuantitiesRichards.computeInterfaceHydraulicConductivity(KMAX);

				/*
				 * Solve PDE
				 */
				variables.waterSuctions = richardsSolver.solve(timeDelta, variables.richardsBottomBCValue,
						variables.richardsTopBCValue, KMAX, variables.kappasInterface, variables.volumes,
						geometry.spaceDeltaZ, variables.ETs, variables.waterSuctions, variables.temperatures,
						variables.parameterID, variables.equationStateID);

			} // close Picard iteration

			/*
			 * compute run-off
			 */
			computeQuantitiesRichards.computeRunOff(KMAX, maxPonding);

			/*
			 * Compute - water volume and total water volume - water content
			 */
			computeQuantitiesRichards.computeWaterVolumeNew(KMAX);
			computeQuantitiesRichards.computeThetasNew(KMAX);
			computeQuantitiesRichards.computeSaturationDegree(KMAX);

			/*
			 * Fluxes
			 */
			computeQuantitiesRichards.computeDarcyVelocities(KMAX);
			computeQuantitiesRichards.computeDarcyVelocitiesCapillary(KMAX);
			computeQuantitiesRichards.computeDarcyVelocitiesGravity(KMAX);
			computeQuantitiesRichards.computePoreVelocities(KMAX);
			computeQuantitiesRichards.computeCelerities(KMAX);
			computeQuantitiesRichards.computeKinematicRatio(KMAX);

			/*
			 * compute error
			 */
			computeQuantitiesRichards.computeError(KMAX, timeDelta);

		}

		outWaterSuctions = variables.waterSuctions;
		outWaterContent = variables.thetasNew;
		outVolumes = variables.volumesNew;
		outSaturationDegree = variables.saturationDegree;
		outDarcyVelocity = variables.darcyVelocities;
		outDarcyVelocityCapillary = variables.darcyVelocitiesCapillary;
		outDarcyVelocityGravity = variables.darcyVelocitiesGravity;
		outPoreVelocity = variables.poreVelocities;
		outCelerity = variables.celerities;
		outKinematicRatio = variables.kinematicRatio;
		outErrorVolume = variables.errorVolume;
		outTopBCValue = variables.richardsTopBCValue * tTimeStep * 1000;
		outBottomBCValue = variables.richardsBottomBCValue;
		outRunOff = variables.runOff / tTimeStep;
		outAppliedRootUptake = variables.ETs;

		if (inSaveDate != null && saveDate == 1) {
			// index-parallel with RichardsSolver1D's own 14-entry bundle, with
			// outAppliedRootUptake (variables.ETs) appended as an extra 15th entry
			// specific to this solver
			outputToBuffer.add(variables.waterSuctions);
			outputToBuffer.add(variables.thetasNew);
			outputToBuffer.add(variables.volumesNew);
			outputToBuffer.add(variables.saturationDegree);
			outputToBuffer.add(variables.darcyVelocities);
			outputToBuffer.add(variables.darcyVelocitiesCapillary);
			outputToBuffer.add(variables.darcyVelocitiesGravity);
			outputToBuffer.add(variables.poreVelocities);
			outputToBuffer.add(variables.celerities);
			outputToBuffer.add(variables.kinematicRatio);
			outputToBuffer.add(new double[] { variables.errorVolume });
			outputToBuffer.add(new double[] { variables.richardsTopBCValue * tTimeStep * 1000 }); // I want to have
																									// rainfall height
																									// instead of water
																									// flux
			outputToBuffer.add(new double[] { variables.richardsBottomBCValue });
			outputToBuffer.add(new double[] { variables.runOff / tTimeStep }); // surface runoff
			outputToBuffer.add(variables.ETs); // 15th, extra: applied root uptake (see outAppliedRootUptake)
			doProcessBuffer = true;
		} else {
			// System.out.println("SaveDate = " + saveDate);
		}
		step++;

	} //// MAIN CYCLE END ////

} /// CLOSE Richards1d ///
