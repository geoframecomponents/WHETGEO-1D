package org.geoframe.whetgeo;

import java.io.File;
import java.util.Map;

import org.geoframe.whetgeo1d.io.Whetgeo1DInputsBuilder;
import org.geoframe.whetgeo1d.io.Whetgeo1DInputsHandler;
import org.hortonmachine.dbs.compat.ADb;
import org.hortonmachine.dbs.compat.EDb;

/**
 * {@link Whetgeo1DInputsHandler#cellAt(double)} and
 * {@link Whetgeo1DInputsHandler#profileOnCells(double[], double[], double)} on
 * a grid of two layers with different cell sizes and a pond on top.
 *
 * @author Andrea Antonello (https://g-ant.eu)
 */
public class TestWhetgeo1DGridQueries extends WGTestCase {

	private static final double EPS = 1e-12;

	public void testCellAtAndProfileOnCells() throws Exception {
		String gpkg = getTmpPath("GridQueries", ".gpkg");
		new File(gpkg).delete();
		try (ADb db = EDb.GEOPACKAGE.getDb()) {
			db.open(gpkg);
			// 10 cells of 1 cm above 4 cells of 10 cm, and the pond
			new Whetgeo1DInputsBuilder(db)//
					.layer(0.0, 10, 1, 1)//
					.layer(-0.1, 4, 1, 1)//
					.domainBottom(-0.5)//
					.pseudoCell(0, 1, 1.0, "pond")//
					.initialCondition(0.0, -0.5, 293.15)//
					.initialCondition(-0.5, 0.0, 293.15)//
					.parameterSet(Map.of("thetaS", 0.4, "thetaR", 0.05, "n", 1.5, "alpha", 2.0, "Ks", 1e-5))//
					.vanGenuchtenSlots()//
					.write();

			try (Whetgeo1DInputsHandler handler = new Whetgeo1DInputsHandler(db)) {
				handler.read();
				assertEquals(15, handler.KMAX);
				// the cell centres follow the size of each layer, bottom up
				assertEquals(-0.45, handler.eta[0], EPS);
				assertEquals(-0.15, handler.eta[3], EPS);
				assertEquals(-0.095, handler.eta[4], EPS);
				assertEquals(-0.005, handler.eta[13], EPS);

				assertEquals(0, handler.cellAt(-0.5));
				assertEquals(0, handler.cellAt(-0.42));
				// on the interface of the two layers: the lower cell
				assertEquals(3, handler.cellAt(-0.1));
				assertEquals(4, handler.cellAt(-0.0955));
				// the surface is in the top soil cell, never in the pond
				assertEquals(13, handler.cellAt(0.0));
				try {
					handler.cellAt(0.01);
					fail("above the grid");
				} catch (IllegalArgumentException e) {
					// expected
				}

				// value = 1 - 10 * eta between 0 and -0.3 m, -1 below
				double[] etas = { 0.0, -0.3 };
				double[] values = { 1.0, 4.0 };
				double[] profile = handler.profileOnCells(etas, values, -1.0);
				assertEquals("one value per soil cell, no pond", 14, profile.length);
				assertEquals(-1.0, profile[0], EPS); // -0.45
				assertEquals(-1.0, profile[1], EPS); // -0.35
				assertEquals(3.5, profile[2], EPS); // -0.25
				assertEquals(2.5, profile[3], EPS); // -0.15
				assertEquals(1.95, profile[4], EPS); // -0.095
				assertEquals(1.05, profile[13], EPS); // -0.005

				// the order of the points does not matter
				double[] reversed = handler.profileOnCells(new double[] { -0.3, 0.0 }, new double[] { 4.0, 1.0 }, -1.0);
				for (int i = 0; i < profile.length; i++) {
					assertEquals(profile[i], reversed[i], EPS);
				}
			}
		} finally {
			new File(gpkg).delete();
		}
	}
}
