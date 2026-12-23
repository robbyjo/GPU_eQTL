/* Copyright 2026 Roby Joehanes; GNU GPL version 3. */
package gov.nih.eqtl;

import static org.junit.jupiter.api.Assertions.*;

import gov.nih.gpu.GpuContext;
import gov.nih.gpu.GpuContextPool;
import gov.nih.gpu.GpuDevice;
import java.lang.reflect.Proxy;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;

class QPooledProductTilesTest {
    @Test void reusesOnlyThisFitsColumnsAndClearsPartialTilePadding() throws Exception {
        var data = QPooledPedigreeModelTest.data();
        var fit = QPooledPedigreeModelTest.model(data)
                .geometry(IntStream.range(0,data.y().length).toArray()).fit(data.y());
        var device = (GpuDevice) Proxy.newProxyInstance(getClass().getClassLoader(),new Class[]{GpuDevice.class},
                (proxy,method,args) -> "cuda");
        Thread owner = Thread.currentThread();
        var fail = new AtomicBoolean();
        double[][] buffers = new double[2][];
        var context = (GpuContext) Proxy.newProxyInstance(getClass().getClassLoader(),new Class[]{GpuContext.class},
            (proxy,method,args) -> {
                if (method.getName().equals("getDevice")) return device;
                if (!method.getName().equals("executeDoubleKernel")) throw new AssertionError(method);
                assertSame(owner,Thread.currentThread());
                if (fail.get()) throw new ArithmeticException("test failure");
                double[] left=(double[])args[0], right=(double[])args[1];
                int stride=(int)args[4], cols=(int)args[5];
                if (buffers[1]!=null) assertSame(buffers[1],right);
                if (buffers[0]!=null && left.length==buffers[0].length) assertSame(buffers[0],left);
                buffers[0]=left;
                buffers[1]=right;
                double[] output=new double[(int)args[2]];
                for(int i=0;i<left.length/stride;i++)
                    for(int j=0;j<cols;j++)
                        for(int k=0;k<stride;k++)
                            output[i*cols+j]+=left[i*stride+k]*right[k*cols+j];
                return output;
            });
        var contexts=new GpuContext[]{context};
        try(var pool=GpuContextPool.borrowed(contexts);
            var workers=QConditionalRowWorkers.open(3,contexts)) {
            assertEquals(Math.min(3,Runtime.getRuntime().availableProcessors()),workers.workersFor(64));
            var scan=new QPooledScoreRunner.ProductTiles(fit,pool,workers);
            for(int count:new int[]{32,17,31,1,33}) {
                double[][] g=new double[count][data.y().length];
                for(int i=0;i<count;i++) for(int j=0;j<g[i].length;j++) g[i][j]=Math.sin(.17*i+j+count);
                double[][] products=scan.products(g);
                int stride=(data.y().length+63)/64*64;
                for(int i=0;i<count;i++) {
                    assertArrayEquals(fit.products(g[i]),products[i],1e-12);
                    for(int j=g[i].length;j<stride;j++)assertEquals(0.0,buffers[0][i*stride+j]);
                }
                for(int i=count*stride;i<buffers[0].length;i++)assertEquals(0.0,buffers[0][i]);
            }
            fail.set(true);
            assertThrows(ArithmeticException.class,()->scan.products(new double[1][data.y().length]));
            assertSame(context,pool.reserveContext());
            pool.releaseContext(context);
        }
    }
}
