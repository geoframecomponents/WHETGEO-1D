/*
  * GNU GPL v3 License
 *
 * Copyright 2020 Niccolo` Tubini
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

package org.geoframe.solvers.toreview;

import java.nio.file.Files;
import java.util.HashMap;

import org.geoframe.whetgeo1d.core.equationstate.EquationStateFactory.StateEquationModel;
import org.geoframe.closureequation.conductivitymodel.ConductivityEquationFactory.CE_MODEL;
import org.geoframe.closureequation.interfaceconductivity.SimpleInterfaceConductivityFactory.SIC_TYPE;
import org.geoframe.closureequation.closureequation.SoilWaterRetentionCurveFactory.SWRC_MODEL;
import org.geoframe.closureequation.conductivitymodel.UnsaturatedHydraulicConductivityTemperatureFactory.UHC_TEMPERATURE_MODEL;
import org.geoframe.whetgeo.WGTestCase;
import org.geoframe.whetgeo1d.core.boundaryconditions.IBoundaryCondition.DiffusionBoundaryConditionType;
import org.geoframe.whetgeo1d.core.boundaryconditions.IBoundaryCondition.RichardsBoundaryConditionType;
import org.geoframe.whetgeo1d.solvers.HeatAdvectionDiffusionSolver1D;
import org.hortonmachine.gears.io.geoframe.HeatAdvectionDiffusionBuffer1D;
import org.hortonmachine.gears.io.geoframe.ReadNetCDFHeatAdvectionDiffusionGrid1D;
import org.hortonmachine.gears.io.geoframe.ReadNetCDFHeatAdvectionDiffusionOutput1D;
import org.hortonmachine.gears.io.geoframe.WriteNetCDFHeatAdvectionDiffusion1D;
import org.hortonmachine.gears.io.timedependent.OmsTimeSeriesIteratorReader;

/**
 * Test the {@link TestHeatAdvectionDiffusion} module.
 * 
 * 
 * @author Niccolo' Tubini
 */
public class TestHeatAdvectionDiffusion extends WGTestCase {

	public void testHeatAdvectionDiffusion() throws Exception {

		String startDate = "2003-01-01 00:00";
		String endDate = "2004-01-01 00:00";
		int timeStepMinutes = 60;
		String fId = "ID";

		String pathInternalEnergyTopBC = getRes("/input/TimeSeries/airT_T0135.csv");
		String pathInternalEnergyBottomBC = getRes("/input/TimeSeries/bottomT_T0135.csv");
		String pathRichardsTopBC = getRes("/input/TimeSeries/Precip_T0135.csv");
		String pathRichardsBottomBC = getRes("/input/TimeSeries/Precip_T0135.csv");
		String pathSaveDates = getRes("/input/TimeSeries/saveDates_T0135.csv");
		String pathGrid = getRes("/input/Grid_NetCDF/Heat_advection_diffusion.nc");
		String pathOutput = Files.createTempFile("Sim_heat_advection_diffusion_", ".nc").toString();

		var topInternalEnergyBC = DiffusionBoundaryConditionType.TOP_DIRICHLET;
		var bottomInternalEnergyBC = DiffusionBoundaryConditionType.BOTTOM_DIRICHLET;
		var topRichardsBC = RichardsBoundaryConditionType.TOP_COUPLED;
		var bottomRichardsBC = RichardsBoundaryConditionType.BOTTOM_FREE_DRAINAGE;

		String outputDescription = "\n" + "Richards' equation coupled with the heat advection-diffusion equation";

		int writeFrequency = 1000000;

		OmsTimeSeriesIteratorReader topInternalEnergyBCReader = getTimeseriesReader(pathInternalEnergyTopBC, fId,
				startDate, endDate, timeStepMinutes);
		OmsTimeSeriesIteratorReader bottomInternalEnergyBCReader = getTimeseriesReader(pathInternalEnergyBottomBC, fId,
				startDate, endDate, timeStepMinutes);
		OmsTimeSeriesIteratorReader topRichardsBCReader = getTimeseriesReader(pathRichardsTopBC, fId, startDate,
				endDate, timeStepMinutes);
		OmsTimeSeriesIteratorReader bottomRichardsBCReader = getTimeseriesReader(pathRichardsBottomBC, fId, startDate,
				endDate, timeStepMinutes);
		OmsTimeSeriesIteratorReader saveDatesReader = getTimeseriesReader(pathSaveDates, fId, startDate, endDate,
				timeStepMinutes);

		HeatAdvectionDiffusionBuffer1D buffer = new HeatAdvectionDiffusionBuffer1D();
		WriteNetCDFHeatAdvectionDiffusion1D writeNetCDF = new WriteNetCDFHeatAdvectionDiffusion1D();
		ReadNetCDFHeatAdvectionDiffusionGrid1D readNetCDF = new ReadNetCDFHeatAdvectionDiffusionGrid1D();

		HeatAdvectionDiffusionSolver1D solver = new HeatAdvectionDiffusionSolver1D();

		readNetCDF.gridFilename = pathGrid;

		readNetCDF.read();

		solver.z = readNetCDF.z;
		solver.spaceDeltaZ = readNetCDF.spaceDelta;
		solver.psiIC = readNetCDF.psi;
		solver.temperature = readNetCDF.temperatureIC;
		solver.controlVolume = readNetCDF.controlVolume;
		solver.soilParticlesDensity = readNetCDF.soilParticlesDensity;
		solver.thermalConductivitySoilParticles = readNetCDF.soilParticlesThermalConductivity;
		solver.specificThermalCapacitySoilParticles = readNetCDF.soilParticlesSpecificHeatCapacity;
		solver.ks = readNetCDF.Ks;
		solver.thetaS = readNetCDF.thetaS;
		solver.thetaR = readNetCDF.thetaR;
		solver.par1SWRC = readNetCDF.par1SWRC;
		solver.par2SWRC = readNetCDF.par2SWRC;
		solver.par3SWRC = readNetCDF.par3SWRC;
		solver.par4SWRC = readNetCDF.par4SWRC;
		solver.par5SWRC = readNetCDF.par5SWRC;
		solver.meltingTemperature = readNetCDF.meltingTemperature;
		solver.alphaSpecificStorage = readNetCDF.alphaSS;
		solver.betaSpecificStorage = readNetCDF.betaSS;
		solver.inEquationStateID = readNetCDF.equationStateID;
		solver.inParameterID = readNetCDF.parameterID;
		solver.closureEquationModel = new SWRC_MODEL[] { SWRC_MODEL.WATER_DEPTH, SWRC_MODEL.VAN_GENUCHTEN };

		solver.richardsEquationStateModel = new StateEquationModel[] { StateEquationModel.WATER_DEPTH, StateEquationModel.VAN_GENUCHTEN };
		solver.hydraulicConductivityModel = new CE_MODEL[] { null, CE_MODEL.MUALEM_VAN_GENUCHTEN };
		solver.interfaceHydraulicConductivityType = SIC_TYPE.MAX;
		solver.hydraulicConductivityTemperatureModel = UHC_TEMPERATURE_MODEL.NOTEMPERATURE;

		solver.internalEnergyEquationStateModel = new StateEquationModel[] { StateEquationModel.WATER_HEAT_CAPACITY, StateEquationModel.SOIL_HEAT_CAPACITY };
		solver.thermalConductivityModel = new CE_MODEL[] { CE_MODEL.WATER_THERMAL_CONDUCTIVITY, CE_MODEL.SOIL_THERMAL_CONDUCTIVITY_COSENZA };
		solver.interfaceThermalConductivityType = SIC_TYPE.MAX;
		solver.topRichardsBCType = topRichardsBC;
		solver.bottomRichardsBCType = bottomRichardsBC;
		solver.topInternalEnergyBCType = topInternalEnergyBC;
		solver.bottomInternalEnergyBCType = bottomInternalEnergyBC;
		solver.tTimeStep = 3600;
		solver.timeDelta = 3600;
		solver.newtonTolerance = Math.pow(10, -12);
		solver.nestedNewton = 1;
		solver.picardIteration = 1;
		solver.stationID = 135;

		buffer.writeFrequency = writeFrequency;

		writeNetCDF.fileName = pathOutput;
		writeNetCDF.briefDescritpion = outputDescription;
		writeNetCDF.pathGrid = pathGrid;
		writeNetCDF.pathHeatBottomBC = "";
		writeNetCDF.pathHeatTopBC = "";
		writeNetCDF.pathRichardsBottomBC = "";
		writeNetCDF.pathRichardsTopBC = "";
		writeNetCDF.bottomHeatBC = "";
		writeNetCDF.topHeatBC = "";
		writeNetCDF.bottomRichardsBC = "";
		writeNetCDF.topRichardsBC = "";
		writeNetCDF.swrcModel = "VG";
		writeNetCDF.soilHydraulicConductivityModel = "Mualem VG no temperature";
		writeNetCDF.interfaceHydraulicConductivityModel = "max";
		writeNetCDF.soilThermalConductivityModel = "Cosenza";
		writeNetCDF.interfaceThermalConductivityModel = "max";
		writeNetCDF.writeFrequency = writeFrequency;
		writeNetCDF.spatialCoordinate = readNetCDF.eta;
		writeNetCDF.dualSpatialCoordinate = readNetCDF.etaDual;
		writeNetCDF.controlVolume = readNetCDF.controlVolume;
		writeNetCDF.psi = readNetCDF.psi;
		writeNetCDF.temperatureIC = readNetCDF.temperatureIC;
		writeNetCDF.timeUnits = "Minutes since 01/01/1970 00:00:00 UTC";
		writeNetCDF.timeZone = "UTC";
		writeNetCDF.fileSizeMax = 10000;

		while (topRichardsBCReader.doProcess) {

			topInternalEnergyBCReader.nextRecord();
			HashMap<Integer, double[]> bCValueMap = topInternalEnergyBCReader.outData;
			solver.inInternalEnergyTopBC = bCValueMap;

			bottomInternalEnergyBCReader.nextRecord();
			bCValueMap = bottomInternalEnergyBCReader.outData;
			solver.inInternalEnergyBottomBC = bCValueMap;

			topRichardsBCReader.nextRecord();
			bCValueMap = topRichardsBCReader.outData;
			solver.inRichardsTopBC = bCValueMap;

			bottomRichardsBCReader.nextRecord();
			bCValueMap = bottomRichardsBCReader.outData;
			solver.inRichardsBottomBC = bCValueMap;

			saveDatesReader.nextRecord();
			bCValueMap = saveDatesReader.outData;
			solver.inSaveDate = bCValueMap;

			solver.inCurrentDate = topRichardsBCReader.tCurrent;

			solver.solve();

			buffer.inputDate = solver.inCurrentDate;
			buffer.doProcessBuffer = solver.doProcessBuffer;
			buffer.inputVariable = solver.outputToBuffer;

			buffer.solve();

			writeNetCDF.variables = buffer.myVariable;
			writeNetCDF.doProcess = topRichardsBCReader.doProcess;
			writeNetCDF.writeNetCDF();

		}

		topRichardsBCReader.close();
		bottomRichardsBCReader.close();
		topInternalEnergyBCReader.close();
		bottomInternalEnergyBCReader.close();

//		/*
//		 * ASSERT
//		 */
//		ReadNetCDFHeatAdvectionDiffusionOutput1D readTestData = new ReadNetCDFHeatAdvectionDiffusionOutput1D();
//		readTestData.gridFilename = getRes("/output/Check_heat_advection_diffusion_0000.nc");
//		readTestData.read();
//
//		ReadNetCDFHeatAdvectionDiffusionOutput1D readSimData = new ReadNetCDFHeatAdvectionDiffusionOutput1D();
//		readSimData.gridFilename = pathOutput; //.replace(".nc", "_0000.nc");
//		readSimData.read();
//
//		for (int k = 0; k < readSimData.temperature[(readSimData.temperature.length) - 1].length; k++) {
//			if (Math.abs(readSimData.temperature[(readSimData.temperature.length) - 1][k]
//					- readTestData.temperature[(readTestData.temperature.length) - 1][k]) > Math.pow(10, -11)) {
//				System.out.println("\n\n\t\tERROR: temperature mismatch");
//			}
//		}
//
//		for (int k = 0; k < readSimData.psi[(readSimData.psi.length) - 1].length; k++) {
//			if (Math.abs(readSimData.psi[(readSimData.psi.length) - 1][k]
//					- readTestData.psi[(readTestData.psi.length) - 1][k]) > Math.pow(10, -11)) {
//				System.out.println("\n\n\t\tERROR: psi mismatch");
//			}
//		}

	}

}
