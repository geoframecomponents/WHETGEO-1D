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

package org.geoframe.solvers;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Date;
import java.util.Map;

import org.geoframe.whetgeo1d.core.surfaceproperties.ISurfaceAlbedo.SurfaceAlbedoModel;
import org.geoframe.whetgeo1d.core.surfaceproperties.ISurfaceEmissivity.SurfaceEmissivityModel;
import org.geoframe.whetgeo1d.core.surfaceproperties.ISurfaceAereodynamicResistance.SurfaceAereodynamicResistanceType;
import org.geoframe.whetgeo1d.core.surfaceproperties.ISurfaceWaterVaporResistance.SurfaceWaterVaporResistanceModel;
import org.geoframe.whetgeo1d.core.equationstate.EquationStateFactory.StateEquationModel;
import org.geoframe.closureequation.conductivitymodel.ConductivityEquationFactory.CE_MODEL;
import org.geoframe.closureequation.interfaceconductivity.SimpleInterfaceConductivityFactory.SIC_TYPE;
import org.geoframe.closureequation.closureequation.SoilWaterRetentionCurveFactory.SWRC_MODEL;
import org.geoframe.whetgeo.WGTestCase;
import org.geoframe.whetgeo1d.core.boundaryconditions.IBoundaryCondition.DiffusionBoundaryConditionType;
import org.geoframe.whetgeo1d.io.Whetgeo1DInputsHandler;
import org.geoframe.whetgeo1d.io.Whetgeo1DOutputsHandler;
import org.geoframe.whetgeo1d.solvers.HeatDiffusionSolverWithFreezingThawingWithSurfaceEnergyBalance1D;
import org.hortonmachine.gears.utils.time.ETimeUtilities;

/**
 * Test the heat diffusion freezing-thawing solver with surface energy balance
 * using GeoPackage inputs and outputs via {@link Whetgeo1DInputsHandler} /
 * {@link Whetgeo1DOutputsHandler}.
 *
 * <p>
 * Scenario: a saturated 600 cell column with an insulated (no flux) bottom, 
 * over one winter cycle. The soil is unfrozen at the start, freezes
 * from 2003-01-04, thaws and refreezes in February and is ice free again from
 * 2003-03-24, so the freezing equation of state is used in both directions.
 *
 * <p>
 * The output is compared against
 * {@code /output/Check_HeatDiffusionFreezingThawingSurfaceEnergyBalance.gpkg}:
 * the output of a whole year run of this same setup, accepted as correct and
 * cut to the test window. To keep the file small, the column (state and flux)
 * keeps only the daily step at 01:00, while the surface scalars keep every
 * saved step (every 6 hours), so that the daily cycle of the forcing is
 * covered. An error at any step carries over to the following states, so the
 * daily column check still catches it.
 *
 * @author Niccolo' Tubini
 * @author Andrea Antonello (https://g-ant.eu)
 */
public class TestHeatDiffusionFreezingThawingSurfaceEnergyBalanceGpkg extends WGTestCase {

	/** Saved timestamps in the window: 4 per day for 90 days. */
	private static final int EXPECTED_TIMESTAMPS = 360;

	public void testHeatDiffusionFreezingThawingSurfaceEnergyBalance() throws Exception {

		String startDate = "2003-01-01 01:00";
		String endDate = "2003-04-01 00:00";
		String inputsPath = getRes("/input/gpkg/HeatDiffusionSurfaceEnergyBalance.gpkg");
		String outputsPath = getTmpPath("HeatDiffusionFreezingThawingSurfaceEnergyBalance_output", ".gpkg");
		Files.deleteIfExists(Path.of(outputsPath));

		var bottomBC = DiffusionBoundaryConditionType.BOTTOM_NEUMANN;

		var inputsHandler = new Whetgeo1DInputsHandler(inputsPath);
		inputsHandler.read();

		HeatDiffusionSolverWithFreezingThawingWithSurfaceEnergyBalance1D solver = new HeatDiffusionSolverWithFreezingThawingWithSurfaceEnergyBalance1D();

		solver.z = inputsHandler.z;
		solver.spaceDeltaZ = inputsHandler.spaceDelta;
		solver.psiIC = inputsHandler.psi;
		solver.temperature = inputsHandler.temperatureIC;
		solver.controlVolume = inputsHandler.controlVolume;
		solver.soilParticlesDensity = inputsHandler.soilParticlesDensity;
		solver.thermalConductivitySoilParticles = inputsHandler.soilParticlesThermalConductivity;
		solver.specificThermalCapacitySoilParticles = inputsHandler.soilParticlesSpecificHeatCapacity;
		solver.meltingTemperature = inputsHandler.meltingTemperature;
		solver.ks = inputsHandler.Ks;
		solver.thetaS = inputsHandler.thetaS;
		solver.thetaR = inputsHandler.thetaR;
		solver.par1SWRC = inputsHandler.par1SWRC;
		solver.par2SWRC = inputsHandler.par2SWRC;
		solver.par3SWRC = inputsHandler.par3SWRC;
		solver.par4SWRC = inputsHandler.par4SWRC;
		solver.par5SWRC = inputsHandler.par5SWRC;
		solver.alphaSpecificStorage = inputsHandler.alphaSS;
		solver.betaSpecificStorage = inputsHandler.betaSS;
		solver.surfaceAlbedo = 0.1;
		solver.surfaceEmissivity = 0.95;
		solver.referenceHeight = 10;
		solver.surfaceRoughness = 0.01;
		solver.surfaceZeroHeightDisplacement = 0.0;
		solver.inEquationStateID = inputsHandler.equationStateID;
		solver.inParameterID = inputsHandler.parameterID;
		solver.closureEquationModel = new SWRC_MODEL[] { SWRC_MODEL.VAN_GENUCHTEN_DALL_AMICO };
		solver.equationStateModel = new StateEquationModel[] { StateEquationModel.FREEZING_SOIL_INTERNAL_ENERGY };
		solver.thermalConductivityModel = new CE_MODEL[] { CE_MODEL.SOIL_THERMAL_CONDUCTIVITY_COSENZA };
		solver.interfaceThermalConductivityType = SIC_TYPE.MAX;
		solver.bottomBCType = bottomBC;
		solver.surfaceAlbedoType = SurfaceAlbedoModel.CONSTANT;
		solver.surfaceEmissivityType = SurfaceEmissivityModel.CONSTANT;
		solver.surfaceAereodynamicResistanceType = SurfaceAereodynamicResistanceType.NeutralCondition;
		solver.surfaceWaterVaporResistanceType = SurfaceWaterVaporResistanceModel.FEDDES;
		solver.h1 = 0.1;
		solver.h2 = -5;
		solver.h3 = -15.0;
		solver.h4 = -50.0;
		solver.stationID = 135;
		solver.delta = 0;
		solver.tTimeStep = 3600;
		solver.timeDelta = 3600;
		solver.newtonTolerance = 0.003337000000000;
		solver.nestedNewton = 1;
		solver.picardIteration = 1;

		try (inputsHandler;
			var airTIter = inputsHandler.iterateTimeseries(Whetgeo1DInputsHandler.TABLE_TIMESERIES_AIR_T, startDate, endDate, 1000);
				var swIter = inputsHandler.iterateTimeseries(Whetgeo1DInputsHandler.TABLE_TIMESERIES_SW_RADIATION, startDate, endDate, 1000);
				var lwIter = inputsHandler.iterateTimeseries(Whetgeo1DInputsHandler.TABLE_TIMESERIES_LW_DOWNWELLING, startDate, endDate, 1000);
				var leIter = inputsHandler.iterateTimeseries(Whetgeo1DInputsHandler.TABLE_TIMESERIES_LATENT_HEAT, startDate, endDate, 1000);
				var windIter = inputsHandler.iterateTimeseries(Whetgeo1DInputsHandler.TABLE_TIMESERIES_WIND_VELOCITY, startDate, endDate, 1000);
				var bottomBCIter = inputsHandler.iterateTimeseries(Whetgeo1DInputsHandler.TABLE_TIMESERIES_NO_FLUX, startDate, endDate, 1000);
				var writer = new Whetgeo1DOutputsHandler(outputsPath, 500)) {

			writer.writeIntervalMinutes = 60 * 6; // write every 6 hours

			// the top has no boundary condition type
			writer.describe(inputsHandler, null, bottomBC);

			while (airTIter.next()) {
				swIter.next();
				lwIter.next();
				leIter.next();
				windIter.next();
				bottomBCIter.next();

				long timestamp = airTIter.timestamp();
				solver.inAirT = Map.of(solver.stationID, airTIter.values());
				solver.inShortWave = Map.of(solver.stationID, swIter.values());
				solver.inLongWave = Map.of(solver.stationID, lwIter.values());
				solver.inPotentialLatentHeatFlux = Map.of(solver.stationID, leIter.values());
				solver.inWindVelocity = Map.of(solver.stationID, windIter.values());
				solver.inBottomBC = Map.of(solver.stationID, bottomBCIter.values());
				solver.inCurrentDate = ETimeUtilities.INSTANCE.TIME_FORMATTER_UTC.format(new Date(timestamp));
				solver.solve();

				writer.timestamp = timestamp;
				writer.temperature = solver.outTemperature;
				writer.theta = solver.outTheta;
				writer.iceContent = solver.outIceContent;
				writer.internalEnergy = solver.outInternalEnergy;
				writer.heatFlux = solver.outConductionHeatFlux;
				writer.error = solver.outErrorInternalEnergy;
				writer.airT = solver.outAirT;
				writer.shortWaveOut = solver.outShortWaveOut;
				writer.shortWaveIn = solver.outShortWaveIn;
				writer.longWaveOut = solver.outLongWaveOut;
				writer.longWaveIn = solver.outLongWaveIn;
				writer.sensibleHeatFlux = solver.outSensibleHeatFlux;
				writer.latentHeatFlux = solver.outActualLatentHeatFlux;
				writer.heatFluxBottom = solver.outHeatFluxBottom;
				writer.write();
			}
		} // all iterators and writer closed here

		/*
		 * ASSERT
		 */
		String timestamps = "select distinct timestamp from " + Whetgeo1DOutputsHandler.TABLE_OUTPUT_STATE;
		assertEquals("saved timestamps", EXPECTED_TIMESTAMPS, readRows(outputsPath, timestamps).size());

		// the reference keeps the column only at the daily step at 01:00 UTC
		assertOutputMatchesReference(outputsPath, "Check_HeatDiffusionFreezingThawingSurfaceEnergyBalance.gpkg",
				"(timestamp / 3600000) % 24 = 1");

		// the window must cover the whole winter cycle: ice forms, then melts completely
		String table = Whetgeo1DOutputsHandler.TABLE_OUTPUT_STATE;
		double maxIce = readRows(outputsPath, "select 'max', max(ice_content) from " + table).get("max")[0];
		assertTrue("no ice formed in the test window", maxIce > 0.01);
		double lastIce = readRows(outputsPath, "select 'max', max(ice_content) from " + table
				+ " where timestamp = (select max(timestamp) from " + table + ")").get("max")[0];
		assertEquals("ice left at the end of the window", 0.0, lastIce);
	}
}
