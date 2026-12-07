//package it.geoframe.blogspot.whetgeo1d.solvers;
//
//	
//}

/*
 * GNU GPL v3 License
 *
 * Copyright 2019 Niccolo` Tubini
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

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import org.geoframe.closureequation.closureequation.Parameters;
import org.geoframe.whetgeo1d.core.surfaceproperties.ISurfaceAereodynamicResistance.SurfaceAereodynamicResistanceType;
import org.geoframe.whetgeo1d.core.surfaceproperties.ISurfaceAlbedo.SurfaceAlbedoModel;
import org.geoframe.whetgeo1d.core.surfaceproperties.ISurfaceEmissivity.SurfaceEmissivityModel;
import org.geoframe.whetgeo1d.core.surfaceproperties.ISurfaceWaterVaporResistance.SurfaceWaterVaporResistanceModel;
import org.geoframe.whetgeo1d.core.equationstate.EquationStateFactory.StateEquationModel;
import org.geoframe.closureequation.closureequation.SoilWaterRetentionCurveFactory.SWRC_MODEL;
import org.geoframe.closureequation.conductivitymodel.ConductivityEquationFactory.CE_MODEL;
import org.geoframe.closureequation.interfaceconductivity.SimpleInterfaceConductivityFactory.SIC_TYPE;
import org.geoframe.closureequation.equationstate.EquationState;
import org.geoframe.whetgeo1d.core.boundaryconditions.IBoundaryCondition;
import org.geoframe.whetgeo1d.core.boundaryconditions.IBoundaryCondition.DiffusionBoundaryConditionType;
import org.geoframe.whetgeo1d.core.derivedquantities.ComputeQuantitiesHeatDiffusionFreezingThawingWithSurfaceEnergyBalance;
import org.geoframe.whetgeo1d.core.finitevolume.HeatDiffusionWithSurfaceEnergyBalance1DKernel;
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


@Description("Solve the pure heat diffusion equation in the conservative form for the 1D domain considering freezing and thawing of water.")
@Documentation("")
@Author(name = "Niccolo' Tubini, and Riccardo Rigon", contact = "tubini.niccolo@gmail.com")
@Keywords("Hydrology, Frozen soil, heat diffusion, Surface energy balance,")
@Bibliography("Casulli and Zanolli (2010), Tubini et al. (2020)")
//@Label()
//@Name()
//@Status()
@License("General Public License Version 3 (GPLv3)")
public class HeatDiffusionSolverWithFreezingThawingWithSurfaceEnergyBalance1D extends HMModel {

	/*
	 * WATER THERMAL PROPERTIES
	 */
	
	@Description("Water density. Default value 1000.0 [kg m-3].")
	@In 
	@Unit ("kg m-3")
	public double waterDensity = 1000.0;

	@Description("Ice density. Default value 920.0 [kg m-3].")
	@In 
	@Unit ("kg m-3")
	public double iceDensity = 920.0;

	@Description("Specific thermal capacity of water. Default value 4188.0 [J kg-1 K-1].")
	@In 
	@Unit ("J kg-1 K-1")
	public double specificThermalCapacityWater = 4188.0;

	@Description("Specific thermal capacity of ice. Default value 2117.0 [J kg-1 K-1].")
	@In 
	@Unit ("J kg-1 K-1")
	public double specificThermalCapacityIce = 2117.0;

	@Description("Thermal conductivity of water. Default value 0.6 [W m-1 K-1].")
	@In 
	@Unit ("W m-1 K-1")
	public double thermalConductivityWater = 0.6;

	@Description("Thermal conductivity of ice. Default value 2.29 [W m-1 K-1].")
	@In 
	@Unit ("W m-1 K-1")
	public double thermalConductivityIce = 2.29;

	@Description("Latent heat of fusion. Default value 333700 [J kg-1].")
	@In 
	@Unit ("J kg-1")
	public double latentHeatFusion = 333700;
	

	/*
	 * SOIL PARAMETERS
	 */
	@Description("The hydraulic conductivity at saturation")
	@In 
	@Unit ("m/s")
	public double[] ks;

	@Description("Saturated water content")
	@In 
	@Unit ("-")
	public double[] thetaS;

	@Description("Residual water content")
	@In 
	@Unit ("-")
	public double[] thetaR;

	@Description("First parameter of SWRC")
	@In 
	@Unit ("-")
	public double[] par1SWRC;

	@Description("Second parameter of SWRC")
	@In 
	@Unit ("-")
	public double[] par2SWRC;

	@Description("Third parameter of SWRC")
	@In 
	@Unit ("-")
	public double[] par3SWRC;

	@Description("Fourth parameter of SWRC")
	@In 
	@Unit ("-")
	public double[] par4SWRC;

	@Description("Fifth parameter of SWRC")
	@In 
	@Unit ("-")
	public double[] par5SWRC;

	@Description("Aquitard compressibility")
	@In 
	@Unit ("1/Pa")
	public double[] alphaSpecificStorage;

	@Description("Water compressibility")
	@In 
	@Unit ("1/Pa")
	public double[] betaSpecificStorage;

	@Description("Coefficient for water suction dependence on temperature")
	@In 
	@Unit ("K")
	public double beta0 = -776.45;

	@Description("Reference temperature for soil water content")
	@In 
	@Unit ("K")
	public double referenceTemperatureSWRC = 278.15;
	
	@Description("Reference temperature to compute internal energy")
	@In 
	@Unit ("K")
	public double referenceTemperatureInternalEnergy = 273.15;
	
	@Description("Soil particles density")
	@In 
	@Unit ("kg m-3")
	public double[] soilParticlesDensity;

	@Description("Specific thermal capacity of soil particles")
	@In 
	@Unit ("J kg-1 K-1")
	public double[] specificThermalCapacitySoilParticles;

	@Description("Thermal conductivity of soil particles")
	@In 
	@Unit ("W m-1 K-1")
	public double[] thermalConductivitySoilParticles;
	
	@Description("Surface albedo")
	@In 
	@Unit ("-")
	public double surfaceAlbedo;
	
	@Description("Surface emissivity")
	@In 
	@Unit ("-")
	public double surfaceEmissivity;

	@Description("Melting temperature")
	@In 
	@Unit ("K")
	public double[] meltingTemperature;
	
	@Description("Control volume label defining the equation state")
	@In 
	@Unit("-")
	public int[] inEquationStateID;

	@Description("Control volume label defining the set of the paramters")
	@In 
	@Unit("-")
	public int[] inParameterID;
	
	/*
	 * MODELS
	 * - closure equation
	 * - conductivity model
	 * - interface conductivity model
	 */
	@Description("Closure equation model for the soil water retention curve. Use SWRC_MODEL enum.")
	@In 
	public SWRC_MODEL[] closureEquationModel;
	
	@Description("Equation state model. Use StateEquationModel enum.")
	@In 
	public StateEquationModel[] equationStateModel;

	@Description("Thermal conductivity model. Use CE_MODEL enum.")
	@In 
	public CE_MODEL[] thermalConductivityModel;

	@Description("Method to compute the thermal conductivity at the control volume interfaces. Use SIC_TYPE enum.")
	@In
	public SIC_TYPE interfaceThermalConductivityType;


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

	/*
	 * TIME STEP
	 */
	@Description("Time amount at every time-loop")
	@In
	@Unit ("s")
	public double tTimeStep;

	@Description("Time step of integration")
	@In
	@Unit ("s")
	public double timeDelta;

	/*
	 * ITERATION PARAMETERS
	 */
	@Description("Tolerance for Newton iteration")
	@In
	public double newtonTolerance;

	@Description("Control parameter for nested Newton algorithm:"
			+"0 --> simple Newton method"
			+"1 --> nested Newton method")
	@In
	public int nestedNewton; 

	@Description("Damped factor for Newton algorithm")
	@In
	public double delta = 0.0; 
	
	@Description("Number of Picard iteration to update the diffusive flux matrix")
	@In
	public int picardIteration=1;

	/*
	 *  BOUNDARY CONDITIONS
	 */
	@Description("The station ID in the timeseries file")
	@In
	@Unit ("-")
	public int stationID;
		
	@Description("The HashMap with the time series of the incoming short-wave radiation")
	@In
	@Unit ("W m-2")
	public Map<Integer, double[]> inShortWave;
	
	@Description("The HashMap with the time series of the incoming long-wave radiation")
	@In
	@Unit ("W m-2")
	public Map<Integer, double[]> inLongWave;
	
	@Description("The HashMap with the time series of air temperature")
	@In
	@Unit ("C")
	public Map<Integer, double[]> inAirT;
	
	@Description("The HashMap with the time series of wind velocity")
	@In
	@Unit ("m/s")
	public Map<Integer, double[]> inWindVelocity;

	@Description("The HashMap with the time series of potential evapotranspiration")
	@In
	@Unit ("W m-2")
	public Map<Integer, double[]> inPotentialLatentHeatFlux;
	
	@Description("The HashMap with the time series of the boundary condition at the bottom of soil column")
	@In
	@Unit ("m")
	public Map<Integer, double[]> inBottomBC;
	
	@Description("It is possibile to chose among 2 different kind "
			+ "of boundary condition at the bottom of the domain: "
			+ "- Dirichlet boundary condition --> Bottom Dirichlet"
			+ "- Neumann boundary condition --> Bottom Neumann")
	@In 
	public DiffusionBoundaryConditionType bottomBCType;
	
	@Description("")
	@In 
	public SurfaceAlbedoModel surfaceAlbedoType;
	
	@Description("")
	@In 
	public SurfaceEmissivityModel surfaceEmissivityType;
	
	@Description("")
	@In 
	public SurfaceAereodynamicResistanceType surfaceAereodynamicResistanceType;
	
	@Description("")
	@In 
	public SurfaceWaterVaporResistanceModel surfaceWaterVaporResistanceType;

	@Description("")
	@In
	@Unit ("")
	public HashMap<Integer, double[]> inSaveDate;
	
	@Description("Reference height for the sensible heat flux at soil surface")
	@In
	@Unit ("m")
	public double referenceHeight;
	
	@Description("Roughness length of soil surface")
	@In
	@Unit ("m")
	public double surfaceRoughness;
	
	@Description("Zero height displacement")
	@In
	@Unit ("m")
	public double surfaceZeroHeightDisplacement;
	
	@Description("")
	@In
	public double h1 = -0.5;
	
	@Description("")
	@In
	public double h2 = -5;
	
	@Description("")
	@In
	public double h3 = -15;
	
	@Description("")
	@In
	public double h4 = -55;

	@Description("The current date of the simulation.")
	@In
	@Out
	public String inCurrentDate;


	/*
	 * OUTPUT
	 */
	@Description("Output temperature")
	@Out
	public double[] outTemperature;
	
	@Description("Output water content")
	@Out
	public double[] outTheta;
	
	@Description("Output ice content")
	@Out
	public double[] outIceContent;
	
	@Description("Output internal energy")
	@Out
	public double[] outInternalEnergy;
	
	@Description("Output conduction heat flux")
	@Out
	public double[] outConductionHeatFlux;
	
	@Description("Output error in internal energy")
	@Out
	public double outErrorInternalEnergy;
	
	@Description("Output air temperature")
	@Out
	public double outAirT;
	
	@Description("Output short-wave radiation out")
	@Out
	public double outShortWaveOut;
	
	@Description("Output short-wave radiation in")
	@Out
	public double outShortWaveIn;
	
	@Description("Output long-wave radiation out")
	@Out
	public double outLongWaveOut;
	
	@Description("Output long-wave radiation in")
	@Out
	public double outLongWaveIn;
	
	@Description("Output sensible heat flux")
	@Out
	public double outSensibleHeatFlux;
	
	@Description("Output actual latent heat flux")
	@Out
	public double outActualLatentHeatFlux;
	
	@Description("Output heat flux at the bottom of the domain")
	@Out
	public double outHeatFluxBottom;
	
	
	@Description("ArrayList of variable to be stored in the buffer writer")
	@Out
	public ArrayList<double[]> outputToBuffer;


	@Description("Control variable")
	@Out
	public boolean doProcessBuffer;

	//////////////////////////////////////////
	//////////////////////////////////////////
	

	@Description("Maximun number of Newton iterations")
	private final int MAXITER_NEWT = 50;

	@Description("Number of control volume for domain discetrization")
	@Unit (" ")
	private int KMAX; 

	@Description("It is needed to iterate on the date")
	private int step;

	@Description("Control value to save output:"
			+ "- 1 save the current time step output"
			+ "- 0 do not save")
	private double saveDate;


	private HeatDiffusionWithSurfaceEnergyBalance1DKernel heatDiffusionSolver;
	private WGProblemQuantities variables;
	private WGGeometry geometry;
	private Parameters parameters;
	private ComputeQuantitiesHeatDiffusionFreezingThawingWithSurfaceEnergyBalance computeQuantities;
	private IBoundaryCondition bottomBoundaryCondition;

	@Execute
	public void solve() {



		if(step==0){
			KMAX = psiIC.length;

			variables = new WGProblemQuantities(psiIC, temperature, inEquationStateID, inParameterID);
			geometry = new WGGeometry(z, spaceDeltaZ, controlVolume);
			parameters = new Parameters(waterDensity, iceDensity, specificThermalCapacityWater,
					specificThermalCapacityIce, thermalConductivityWater, thermalConductivityIce, latentHeatFusion, referenceTemperatureInternalEnergy,
					referenceTemperatureSWRC, beta0,
					thetaS, thetaR, soilParticlesDensity, specificThermalCapacitySoilParticles, thermalConductivitySoilParticles,
					meltingTemperature, par1SWRC, par2SWRC, par3SWRC, par4SWRC, par5SWRC, ks, alphaSpecificStorage, betaSpecificStorage);

			computeQuantities = new ComputeQuantitiesHeatDiffusionFreezingThawingWithSurfaceEnergyBalance(closureEquationModel, equationStateModel, thermalConductivityModel, interfaceThermalConductivityType, bottomBCType,
					surfaceAlbedoType, surfaceEmissivityType, surfaceAereodynamicResistanceType, surfaceWaterVaporResistanceType, variables, geometry, parameters);
			
			outputToBuffer = new ArrayList<double[]>();

			List<EquationState> equationState = computeQuantities.getInternalEnergyStateEquation();
			
			bottomBoundaryCondition = IBoundaryCondition.createDiffusionBoundaryCondition(bottomBCType);
			
			heatDiffusionSolver = new HeatDiffusionWithSurfaceEnergyBalance1DKernel(bottomBoundaryCondition, KMAX, nestedNewton, newtonTolerance, delta, MAXITER_NEWT, equationState);

			variables.referenceHeight = referenceHeight;
			variables.surfaceRoughness = surfaceRoughness;
			variables.surfaceAlbedo = surfaceAlbedo;
			variables.surfaceEmissivity = surfaceEmissivity;
			
			variables.h1 = h1;
			variables.h2 = h2;
			variables.h3 = h3;
			variables.h4 = h4;

		} // close step==0

		doProcessBuffer = false;


		variables.internalEnergyTopBCValue = 0.0;
		variables.shortWaveIn = inShortWave.get(stationID)[0];
		variables.longWaveIn = inLongWave.get(stationID)[0];
		variables.airT = inAirT.get(stationID)[0] + 273.15;
		variables.windVelocity = inWindVelocity.get(stationID)[0];
		variables.potentialLatentHeatFlux = inPotentialLatentHeatFlux.get(stationID)[0];

		
		variables.internalEnergyBottomBCValue = 0.0;
		if(bottomBCType == DiffusionBoundaryConditionType.BOTTOM_NEUMANN) {
			variables.internalEnergyBottomBCValue = inBottomBC.get(stationID)[0];
		} else {
			variables.internalEnergyBottomBCValue = inBottomBC.get(stationID)[0] + 273.15;
		}

		if(inSaveDate != null) {
			saveDate = -1.0;
			saveDate = inSaveDate.get(stationID)[0];
		}
		outputToBuffer.clear();

		double sumTimeDelta = 0;

		
		while(sumTimeDelta < tTimeStep) {

			
			if(sumTimeDelta + timeDelta>tTimeStep) {
				timeDelta = tTimeStep - sumTimeDelta;
			}
			sumTimeDelta = sumTimeDelta + timeDelta;

			/*
			 * Compute internal energy
			 */
			computeQuantities.computeInternalEnergy(KMAX);

			
			/*
			 * Compute xStar
			 */
			computeQuantities.computeXStar(KMAX);

			computeQuantities.computeThetas(KMAX);
			
			computeQuantities.computeSensibleHeatCoefficient();
			
			computeQuantities.computeSurfaceAlbedo(KMAX);
			
			computeQuantities.computeSurfaceEmissivity(KMAX);
			
			computeQuantities.computeActualLatentHeatFlux(KMAX);
			

			/*
			 * Solve PDE
			 */
			for(int picard=0; picard<picardIteration; picard++) {

				/*
				 * Compute thermal conductivity
				 * 
				 */	
				computeQuantities.computeThermalConductivity(KMAX);
				
				computeQuantities.computeInterfaceThermalConductivity(KMAX);
				
				computeQuantities.computeLinearizedLongWaveOut(KMAX);

				/*
				 * Solve PDE
				 */
				variables.temperatures = heatDiffusionSolver.solve(timeDelta, variables.internalEnergyBottomBCValue, variables.shortWaveIn, variables.longWaveIn, variables.surfaceAlbedo, variables.surfaceEmissivity, variables.linearizedLongWaveOut, variables.sensibleHeatCoefficient, variables.actualLatentHeatFlux, variables.airT,
						KMAX, variables.lambdasInterface, variables.internalEnergys, geometry.spaceDeltaZ, variables.heatSourcesSinksTerm, variables.temperatures, variables.waterSuctions, variables.parameterID, variables.equationStateID);

			} // close Picard iteration
			

			/*
			 * Compute 
			 * - internal energy and total internal energy
			 * - liquid water content
			 * - ice content
			 */
			computeQuantities.computeInternalEnergyNew(KMAX);
		
			computeQuantities.computeThetas(KMAX);
			
			computeQuantities.computeIceContent(KMAX);

			/*
			 * Compute fluxes
			 */
			computeQuantities.computeLongWaveOut(KMAX);

			computeQuantities.computeShortWaveOut();
			
			computeQuantities.computeSensibleHeatFlux(KMAX);
			
			computeQuantities.computeConductionHeatFlux(KMAX);
			
			/*
			 * Compute error
			 */
			computeQuantities.computeErrorDiffusion(KMAX, timeDelta);

		}

		outTemperature = variables.temperatures;
		outTheta = variables.thetas;
		outIceContent = variables.iceContent;
		outInternalEnergy = variables.internalEnergys;
		outConductionHeatFlux = variables.conductionHeatFluxs;
		outErrorInternalEnergy = variables.errorInternalEnergy;
		outAirT = variables.airT;
		outShortWaveOut = variables.shortWaveOut;
		outShortWaveIn = variables.shortWaveIn;
		outLongWaveOut = variables.longWaveOut;
		outLongWaveIn = variables.longWaveIn;
		outSensibleHeatFlux = variables.sensibleHeatFlux;
		outActualLatentHeatFlux = variables.actualLatentHeatFlux;
		outHeatFluxBottom = variables.heatFluxBottom;
		

		if(inSaveDate != null && saveDate == 1) {
			outputToBuffer.add(variables.temperatures);
			outputToBuffer.add(variables.thetas);
			outputToBuffer.add(variables.iceContent);
			outputToBuffer.add(variables.internalEnergys);
			outputToBuffer.add(variables.conductionHeatFluxs);
			outputToBuffer.add(new double[] {variables.errorInternalEnergy});
			outputToBuffer.add(new double[] {variables.airT});
			outputToBuffer.add(new double[] {variables.shortWaveOut});
			outputToBuffer.add(new double[] {variables.shortWaveIn});
			outputToBuffer.add(new double[] {variables.longWaveOut});
			outputToBuffer.add(new double[] {variables.longWaveIn});
			outputToBuffer.add(new double[] {variables.sensibleHeatFlux});
			outputToBuffer.add(new double[] {variables.actualLatentHeatFlux});
			outputToBuffer.add(new double[] {variables.heatFluxBottom});
			doProcessBuffer = true;
		}
		step++;

	} //// MAIN CYCLE END ////

}  /// CLOSE ///



