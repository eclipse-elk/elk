/*******************************************************************************
 * Copyright (c) 2026 Kiel University and others.
 *
 * This program and the accompanying materials are made available under the
 * terms of the Eclipse Public License 2.0 which is available at
 * http://www.eclipse.org/legal/epl-2.0.

 * This Source Code may also be made available under the following Secondary
 * Licenses when the conditions for such availability set forth in the Eclipse
 * Public License v. 2.0 are satisfied: GPL-3.0 which is available at
 * https://www.gnu.org/licenses/gpl-3.0-standalone.html.
 *
 * SPDX-License-Identifier: EPL-2.0 OR GPL-3.0-or-later
 *******************************************************************************/
package org.eclipse.elk.alg.layered.intermediate.wrapping;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertTrue;

import java.util.Arrays;
import java.util.Collection;

import org.eclipse.elk.alg.layered.options.CuttingStrategy;
import org.eclipse.elk.alg.layered.options.LayeredOptions;
import org.eclipse.elk.alg.layered.options.ValidifyStrategy;
import org.eclipse.elk.alg.layered.options.WrappingStrategy;
import org.eclipse.elk.alg.test.PlainJavaInitialization;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.util.NullElkProgressMonitor;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;
import org.junit.runner.RunWith;
import org.junit.runners.Parameterized;
import org.junit.runners.Parameterized.Parameters;

/**
 * {@code LOOK_BACK} validification must not select the -inf sentinel when a desired cut lies before the first
 * allowed cut, and must select the first unused allowed cut when the offset of an earlier cut moves a target below it
 * (Tycho runs the tests with assertions enabled).
 */
@RunWith(Parameterized.class)
public class LookBackValidifyTest {

    @Parameters(name = "{0}")
    public static Collection<Object[]> strategies() {
        return Arrays.asList(new Object[][] { { WrappingStrategy.SINGLE_EDGE }, { WrappingStrategy.MULTI_EDGE } });
    }

    private static final double TOLERANCE = 1e-9;

    private final WrappingStrategy strategy;

    @BeforeClass
    public static void init() {
        PlainJavaInitialization.initializePlainJavaLayout();
    }

    public LookBackValidifyTest(final WrappingStrategy strategy) {
        this.strategy = strategy;
    }

    /**
     * Two parallel paths of four nodes merge into a chain of nine. No cut is allowed while the paths run in
     * parallel or where they merge into {@code c0}, so the first allowed cut is the one before {@code c1}. The
     * default MSD cut index heuristic wants a cut before that, which must move to the first allowed cut. The graph
     * is then wrapped into three rows: the paths and {@code c0}, {@code c1} to {@code c5}, {@code c6} to {@code c8}.
     *
     * <pre>
     * algorithm: layered
     * elk.layered.wrapping.strategy: SINGLE_EDGE
     * elk.layered.wrapping.validify.strategy: LOOK_BACK
     * node p0 ... node p3
     * node q0 ... node q3
     * node c0 ... node c8
     * edge p0 -> p1  edge p1 -> p2  edge p2 -> p3
     * edge q0 -> q1  edge q1 -> q2  edge q2 -> q3
     * edge p3 -> c0  edge q3 -> c0
     * edge c0 -> c1 ... edge c7 -> c8
     * </pre>
     */
    @Test
    public void testDesiredCutBeforeFirstAllowedCut() {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, LayeredOptions.ALGORITHM_ID);
        graph.setProperty(LayeredOptions.WRAPPING_STRATEGY, strategy);
        graph.setProperty(LayeredOptions.WRAPPING_VALIDIFY_STRATEGY, ValidifyStrategy.LOOK_BACK);

        ElkNode[] p = chain(graph, 4);
        ElkNode[] q = chain(graph, 4);
        ElkNode[] c = chain(graph, 9);
        ElkGraphUtil.createSimpleEdge(p[p.length - 1], c[0]);
        ElkGraphUtil.createSimpleEdge(q[q.length - 1], c[0]);

        new RecursiveGraphLayoutEngine().layout(graph, new NullElkProgressMonitor());

        double row2 = c[1].getY();
        double row3 = c[6].getY();
        assertTrue("the second row lies below the first", c[0].getY() < row2);
        assertTrue("the third row lies below the second", row2 < row3);
        for (ElkNode node : p) {
            assertTrue("p nodes are in the first row", node.getY() < row2);
        }
        for (ElkNode node : q) {
            assertTrue("q nodes are in the first row", node.getY() < row2);
        }
        for (int i = 1; i <= 5; i++) {
            assertEquals("c" + i + " is in the second row", row2, c[i].getY(), TOLERANCE);
        }
        for (int i = 6; i < c.length; i++) {
            assertEquals("c" + i + " is in the third row", row3, c[i].getY(), TOLERANCE);
        }
    }

    /**
     * A chain of nine nodes with the desired cuts 1 and 2, of which only 4 and 8 are allowed. The first cut moves
     * from 1 to 4, which moves the target of the second to 5. That target lies below 8, the first allowed cut not
     * yet used, which must then be selected. The chain is wrapped into three rows: {@code c0} to {@code c3},
     * {@code c4} to {@code c7}, and {@code c8}. Cut improvement is off, so that {@code MULTI_EDGE} keeps the
     * validified cuts.
     *
     * <pre>
     * algorithm: layered
     * elk.layered.wrapping.strategy: SINGLE_EDGE
     * elk.layered.wrapping.cutting.strategy: MANUAL
     * elk.layered.wrapping.cutting.cuts: "[1, 2]"
     * elk.layered.wrapping.validify.strategy: LOOK_BACK
     * elk.layered.wrapping.validify.forbiddenIndices: "[1, 2, 3, 5, 6, 7]"
     * elk.layered.wrapping.multiEdge.improveCuts: false
     * node c0 ... node c8
     * edge c0 -> c1 ... edge c7 -> c8
     * </pre>
     */
    @Test
    public void testTargetBelowFirstUnusedCut() {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, LayeredOptions.ALGORITHM_ID);
        graph.setProperty(LayeredOptions.WRAPPING_STRATEGY, strategy);
        graph.setProperty(LayeredOptions.WRAPPING_CUTTING_STRATEGY, CuttingStrategy.MANUAL);
        graph.setProperty(LayeredOptions.WRAPPING_CUTTING_CUTS, Arrays.asList(1, 2));
        graph.setProperty(LayeredOptions.WRAPPING_VALIDIFY_STRATEGY, ValidifyStrategy.LOOK_BACK);
        graph.setProperty(LayeredOptions.WRAPPING_VALIDIFY_FORBIDDEN_INDICES, Arrays.asList(1, 2, 3, 5, 6, 7));
        graph.setProperty(LayeredOptions.WRAPPING_MULTI_EDGE_IMPROVE_CUTS, false);

        ElkNode[] c = chain(graph, 9);

        new RecursiveGraphLayoutEngine().layout(graph, new NullElkProgressMonitor());

        double row1 = c[0].getY();
        double row2 = c[4].getY();
        double row3 = c[8].getY();
        assertTrue("the second row lies below the first", row1 < row2);
        assertTrue("the third row lies below the second", row2 < row3);
        for (int i = 1; i < 4; i++) {
            assertEquals("c" + i + " is in the first row", row1, c[i].getY(), TOLERANCE);
        }
        for (int i = 5; i < 8; i++) {
            assertEquals("c" + i + " is in the second row", row2, c[i].getY(), TOLERANCE);
        }
    }

    private static ElkNode[] chain(final ElkNode graph, final int length) {
        ElkNode[] nodes = new ElkNode[length];
        for (int i = 0; i < length; i++) {
            nodes[i] = ElkGraphUtil.createNode(graph);
            if (i > 0) {
                ElkGraphUtil.createSimpleEdge(nodes[i - 1], nodes[i]);
            }
        }
        return nodes;
    }

}
